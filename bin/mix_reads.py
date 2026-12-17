#!/usr/bin/env python3
"""Mix labelled read sets into one dataset, with a truth table and a measured composition.

  mix_reads.py --component human:h.fq.gz --component zymo:z.fq.gz \
               --min_quality 7 --min_length 140 \
               -o mix.fq.gz --truth mix.read2truth.tsv --composition mix.composition.tsv

Truth is by construction: a read's label is the component it came from, so no alignment or
classifier decides it. The truth table is written in the two-column read2truth format Hall uses
(read_id<TAB>label), so analysis/score_hall_truth.py scores these datasets unchanged.

Reads under --min_length or --min_quality are dropped here rather than left for the classifier.
Running them through costs time and they are removed before any figure is drawn. Mean quality is
the Phred score of the mean error probability, matching bin/read_qualities.py, so a read dropped
here is a read the evaluation would have dropped later.

Components keep their own labels rather than collapsing to human/microbial, so that a mixture of
real and simulated microbial reads can be compared one against the other afterwards.

Read order is by component, not interleaved: shuffling tens of gigabases needs the whole set in
memory or on disk twice. Every method evaluated here classifies one read at a time, so order does
not reach the result; the manifest's shuffle flag handles the cases where it would.
"""
import argparse
import gzip
import io
import math
import shutil
import subprocess
import sys
from collections import OrderedDict


def open_text(path):
    """Stream a possibly-compressed text file: (handle, process to reap).

    gzip and zstd are piped through their command line tools, which are much faster than the
    python modules on files of this size -- the ARGOS set is 12 GB compressed and is read twice,
    once to count and once to draw. The zstd form is there because Zenodo publishes the bacterial
    set as .zst and the viral set as .gz.
    """
    name = str(path)
    if name.endswith(".zst"):
        command = ["zstd", "-dcq", name]
    elif name.endswith(".gz"):
        if not shutil.which("gzip"):
            return gzip.open(name, "rt"), None
        command = ["gzip", "-dc", name]
    else:
        return open(name, "rt"), None
    if not shutil.which(command[0]):
        raise SystemExit(f"{command[0]} is needed to read {name} but is not on PATH")
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, bufsize=1 << 20)
    return io.TextIOWrapper(proc.stdout, "utf-8"), proc


def reap(proc, path):
    """Fail loudly if the decompressor did: a truncated .zst otherwise looks like a short file."""
    if proc is None:
        return
    proc.stdout.close()
    if proc.wait() != 0:
        raise SystemExit(f"reading {path} failed with exit code {proc.returncode}")


def mean_quality(qual):
    """Phred score of the mean error probability, as bin/read_qualities.py computes it."""
    if not qual:
        return 0.0
    total = sum(10.0 ** (-(ord(c) - 33) / 10.0) for c in qual)
    return -10.0 * math.log10(total / len(qual))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--component", action="append", required=True, metavar="LABEL:PATH",
                   help="repeatable; several files may share a label")
    p.add_argument("--min_quality", type=float, default=7.0)
    p.add_argument("--min_length", type=int, default=140)
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--truth", required=True, help="read_id<TAB>label, as Hall's read2truth")
    p.add_argument("--composition", required=True, help="what the mixture actually came out as")
    p.add_argument("--name", default="mixture", help="dataset name, for the composition table")
    a = p.parse_args()

    components = []
    for spec in a.component:
        if ":" not in spec:
            raise SystemExit(f"--component wants LABEL:PATH, got {spec!r}")
        label, path = spec.split(":", 1)
        components.append((label, path))

    stats = OrderedDict()
    seen = set()
    duplicates = 0

    # mtime 0: byte-identical output for the same inputs, so a resumed run does not redo the
    # work downstream
    with open(a.out, "wb") as fobj, \
            gzip.GzipFile(filename="", fileobj=fobj, mode="wb", mtime=0) as raw, \
            io.TextIOWrapper(raw, "utf-8") as out, open(a.truth, "w") as truth:
        for label, path in components:
            row = stats.setdefault(label, dict(reads_in=0, bases_in=0, reads_out=0, bases_out=0,
                                               dropped_short=0, dropped_lowq=0, files=0))
            row["files"] += 1
            fh, proc = open_text(path)
            try:
                while True:
                    header = fh.readline()
                    if not header:
                        break
                    seq = fh.readline().rstrip("\n")
                    plus = fh.readline()
                    qual = fh.readline().rstrip("\n")
                    if not qual:
                        raise SystemExit(f"{path}: truncated record at {header[:60].strip()!r}")
                    row["reads_in"] += 1
                    row["bases_in"] += len(seq)
                    if len(seq) < a.min_length:
                        row["dropped_short"] += 1
                        continue
                    if mean_quality(qual) < a.min_quality:
                        row["dropped_lowq"] += 1
                        continue
                    read_id = header[1:].split()[0]
                    if read_id in seen:
                        # two components sharing a read id would make truth ambiguous
                        duplicates += 1
                        continue
                    seen.add(read_id)
                    out.write(f"@{read_id}\n{seq}\n+\n{qual}\n")
                    truth.write(f"{read_id}\t{label}\n")
                    row["reads_out"] += 1
                    row["bases_out"] += len(seq)
            finally:
                fh.close()
                reap(proc, path)

    if duplicates:
        print(f"WARNING: dropped {duplicates:,} reads whose ids had already been seen; truth "
              f"cannot be assigned to a read id that appears in two components", file=sys.stderr)

    total_out = sum(r["bases_out"] for r in stats.values()) or 1
    with open(a.composition, "w") as fh:
        fh.write("dataset\tlabel\tfiles\treads_in\tbases_in\treads_out\tbases_out\t"
                 "share_of_bases\tdropped_short\tdropped_lowq\n")
        for label, r in stats.items():
            fh.write(f"{a.name}\t{label}\t{r['files']}\t{r['reads_in']}\t{r['bases_in']}\t"
                     f"{r['reads_out']}\t{r['bases_out']}\t{r['bases_out'] / total_out:.4f}\t"
                     f"{r['dropped_short']}\t{r['dropped_lowq']}\n")

    print(f"{a.name}: {sum(r['reads_out'] for r in stats.values()):,} reads, "
          f"{total_out:,} bases", file=sys.stderr)
    for label, r in stats.items():
        print(f"  {label:<10}{r['bases_out']:>15,} bp  {r['bases_out'] / total_out * 100:>5.1f}%  "
              f"(dropped {r['dropped_short']:,} short, {r['dropped_lowq']:,} low quality)",
              file=sys.stderr)


if __name__ == "__main__":
    main()
