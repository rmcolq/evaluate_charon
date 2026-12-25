#!/usr/bin/env python3
"""Draw a target number of bases from a read set, at random and reproducibly.

  subsample_reads.py --target_bases 1G --seed 3 -o out.fq.gz reads.fq.gz

Every read is kept independently with probability target/total, so the draw is unbiased over the
whole file and the realised total lands near the target rather than exactly on it. Reads are NOT
taken until the target is reached and then stopped: reads arrive off the sequencer in an order
that tracks pore, time and often quality, so stopping early would sample the start of a run rather
than the run. The realised total is written to --stats so the composition of a mixture can be
reported as measured rather than as asked for.

Counting the bases takes a first pass over the file. Pass --total_bases to skip it when a previous
run has already reported it for the same input.

--min_quality and --min_length drop reads during the draw, and the target then counts only reads
that pass. This matters for a mixture: a long-read human sample carries a short low-quality tail
that a simulated microbial set does not, so drawing 1 Gbp from each and filtering afterwards
leaves the human component the smaller one. Filtering during the draw makes the target mean the
same thing on both sides. Mean quality is the Phred score of the mean error probability, matching
bin/read_qualities.py and bin/mix_reads.py.
"""
import argparse
import gzip
import io
import json
import math
import random
import shutil
import subprocess
import sys


def open_text(path):
    """Stream a possibly-compressed text file: (handle, process to reap).

    gzip and zstd are piped through their command line tools, which are much faster than the
    python modules on files of this size -- the ARGOS set is 12 GB compressed and is read twice,
    once to count and once to draw. The zstd form is there because Zenodo publishes the bacterial
    set as .zst and the viral set as .gz.
    """
    name = str(path)
    if name == "-":
        # a stream: whatever is piped in, already uncompressed. It can only be read once, so
        # --total_bases is required alongside it (main() checks).
        return sys.stdin, None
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


def records(paths):
    """Yield (header, seq, plus, qual) from one or more fastq files."""
    for path in paths:
        fh, proc = open_text(path)
        try:
            while True:
                header = fh.readline()
                if not header:
                    break
                seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
                if not qual:
                    raise SystemExit(f"{path}: truncated record at {header[:60].strip()!r}")
                yield header, seq, plus, qual
        finally:
            fh.close()
            reap(proc, path)


def mean_quality(qual):
    """Phred score of the mean error probability, as bin/read_qualities.py computes it."""
    if not qual:
        return 0.0
    total = sum(10.0 ** (-(ord(c) - 33) / 10.0) for c in qual)
    return -10.0 * math.log10(total / len(qual))


def parse_size(value):
    """1500000000, 1.5G, 500M -- the sizes a mixture recipe is written in."""
    text = str(value).strip().upper()
    for suffix, scale in (("G", 1e9), ("M", 1e6), ("K", 1e3)):
        if text.endswith(suffix):
            return int(float(text[:-1]) * scale)
    if text.endswith("BP"):
        text = text[:-2]
    return int(float(text))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("reads", nargs="+",
                   help="fastq or fastq.gz, or - for uncompressed fastq on stdin")
    p.add_argument("--target_bases", required=True, help="e.g. 1G, 1.5G, 500M")
    p.add_argument("--seed", type=int, required=True, help="same seed and input, same draw")
    p.add_argument("-o", "--out", required=True, help="fastq.gz written")
    p.add_argument("--stats", help="json: target, total and realised bases and reads")
    p.add_argument("--total_bases",
                   help="skip the counting pass with a total already known; required with -, "
                        "which cannot be read twice")
    p.add_argument("--min_quality", type=float, default=0.0,
                   help="drop reads below this mean quality during the draw, so the target counts "
                        "only usable reads")
    p.add_argument("--min_length", type=int, default=0)
    a = p.parse_args()

    # counted so that a draw which keeps nothing can say which filter did it: a simulated set with
    # placeholder qualities and one made of short reads both end with "no reads found" otherwise.
    dropped = {"short": 0, "low_quality": 0}
    seen = {"longest": 0, "best_quality": None}

    def passes(seq, qual):
        seen["longest"] = max(seen["longest"], len(seq))
        if len(seq) < a.min_length:
            dropped["short"] += 1
            return False
        if a.min_quality > 0:
            q = mean_quality(qual)
            if seen["best_quality"] is None or q > seen["best_quality"]:
                seen["best_quality"] = q
            if q < a.min_quality:
                dropped["low_quality"] += 1
                return False
        return True

    target = parse_size(a.target_bases)

    if "-" in [str(r) for r in a.reads] and not a.total_bases:
        raise SystemExit("reading from - is a single pass over a stream, so the total cannot be "
                         "counted first: give --total_bases (for an HPRC donor, total_gbp from "
                         "the manifest)")

    if a.total_bases:
        total = parse_size(a.total_bases)
        total_reads = None
    else:
        total, total_reads, skipped = 0, 0, 0
        for _, seq, _, qual in records(a.reads):
            if not passes(seq.rstrip("\n"), qual.rstrip("\n")):
                skipped += 1
                continue
            total += len(seq) - 1
            total_reads += 1
        note = f", skipping {skipped:,} below the filter" if skipped else ""
        print(f"counted {total:,} usable bases in {total_reads:,} reads{note}", file=sys.stderr)

    if total == 0:
        why = f"{dropped['short']:,} shorter than {a.min_length} bp"
        if a.min_quality > 0:
            why += f", {dropped['low_quality']:,} below mean quality {a.min_quality}"
        best = "" if seen["best_quality"] is None else \
            f", best mean quality {seen['best_quality'] + 0.0:.1f}".replace("-0.0", "0.0")
        raise SystemExit(f"no reads passed the filter: {why}. Longest read "
                         f"{seen['longest']:,} bp{best}. If the set is simulated it may carry "
                         f"placeholder qualities; draw it with --min_quality 0.")
    if target > total:
        print(f"WARNING: asked for {target:,} bases but the input holds only {total:,}; "
              f"taking all of it. The mixture will be short of its recipe.", file=sys.stderr)

    prob = min(1.0, target / total)
    rng = random.Random(a.seed)
    kept_bases = kept_reads = 0
    # mtime 0: the same input, target and seed give a byte-identical file, so a resumed run
    # does not redo the work downstream
    with open(a.out, "wb") as fobj, \
            gzip.GzipFile(filename="", fileobj=fobj, mode="wb", mtime=0) as raw, \
            io.TextIOWrapper(raw, "utf-8") as out:
        for header, seq, plus, qual in records(a.reads):
            if not passes(seq.rstrip("\n"), qual.rstrip("\n")):
                continue
            if rng.random() < prob:
                out.write(header); out.write(seq); out.write(plus); out.write(qual)
                kept_bases += len(seq) - 1
                kept_reads += 1

    print(f"kept {kept_reads:,} reads, {kept_bases:,} bases "
          f"({kept_bases / target * 100:.1f}% of the {target:,} asked for)", file=sys.stderr)
    if a.stats:
        with open(a.stats, "w") as fh:
            json.dump(dict(input=list(a.reads), seed=a.seed, target_bases=target,
                           min_quality=a.min_quality, min_length=a.min_length,
                           usable_bases=total, usable_reads=total_reads,
                           kept_bases=kept_bases, kept_reads=kept_reads), fh, indent=2)


if __name__ == "__main__":
    main()
