#!/usr/bin/env python3
"""Drop the reads of a human sample that are not human, by where they align in --refs.

  drop_contaminants.py --sam s.sam --ref_bed T2T_ref.bed -o clean.fq.gz --stats s.json reads.fq.gz

HPRC samples are lymphoblastoid cell lines, so a sample carries EBV as well as its donor's DNA,
and --refs adds fungi and Mycoplasma for the other usual passengers. In a mixture whose truth is
"this read came from the human component", those reads would be counted as human leaks when a
method released them, and every method would look worse than it is.

A read is dropped when its PRIMARY alignment is to a contig of --refs that --ref_bed does not list
as human. Supplementary and secondary alignments are ignored: a human read that shares a stretch
with EBV should not be thrown away for it.

A read that aligns nowhere is KEPT. That is the point of doing it this way rather than keeping
only what maps to T2T: the unmappable, population-specific sequence is the most interesting part
of the residue, and dropping it would quietly bias the whole evaluation toward flattering every
method. Expect this to leave some genuine non-human sequence in the human component; the
composition table reports how much was removed so the remainder can be argued about honestly.

The SAM may be --sam-hit-only: any read it does not mention is taken to have aligned nowhere.
"""
import argparse
import gzip
import io
import json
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


def human_contigs(ref_bed):
    names = set()
    with open(ref_bed) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                names.add(line.split("\t")[0])
    return names


def contaminant_reads(sam_path, human):
    """Read ids whose primary alignment is to a contig that is not human."""
    drop, seen_contigs = set(), {}
    fh, proc = open_text(sam_path)
    try:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.split("\t", 6)
            if len(f) < 4:
                continue
            flag = int(f[1])
            if flag & 0x900 or flag & 0x4:          # secondary, supplementary, unmapped
                continue
            contig = f[2]
            if contig != "*" and contig not in human:
                drop.add(f[0])
                seen_contigs[contig] = seen_contigs.get(contig, 0) + 1
    finally:
        fh.close()
        reap(proc, sam_path)
    return drop, seen_contigs


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("reads", nargs="+")
    p.add_argument("--sam", required=True, help="alignments of these reads to --refs")
    p.add_argument("--ref_bed", required=True, help="the human contigs of --refs")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--stats", help="json: what was dropped, and to which contigs")
    a = p.parse_args()

    human = human_contigs(a.ref_bed)
    if not human:
        raise SystemExit(f"{a.ref_bed}: no contigs read; every read would be called a contaminant")
    drop, contigs = contaminant_reads(a.sam, human)
    print(f"{len(human):,} human contigs; {len(drop):,} reads align primarily elsewhere",
          file=sys.stderr)
    for name, n in sorted(contigs.items(), key=lambda kv: -kv[1])[:8]:
        print(f"  {name:<40}{n:>10,}", file=sys.stderr)

    kept = dropped = kept_bases = 0
    with open(a.out, "wb") as fobj, \
            gzip.GzipFile(filename="", fileobj=fobj, mode="wb", mtime=0) as raw, \
            io.TextIOWrapper(raw, "utf-8") as out:
        for path in a.reads:
            fh, proc = open_text(path)
            try:
                while True:
                    header = fh.readline()
                    if not header:
                        break
                    seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
                    if not qual:
                        raise SystemExit(f"{path}: truncated record")
                    if header[1:].split()[0] in drop:
                        dropped += 1
                        continue
                    out.write(header); out.write(seq); out.write(plus); out.write(qual)
                    kept += 1
                    kept_bases += len(seq) - 1
            finally:
                fh.close()
                reap(proc, path)

    print(f"kept {kept:,} reads ({kept_bases:,} bases), dropped {dropped:,}", file=sys.stderr)
    if a.stats:
        with open(a.stats, "w") as fh:
            json.dump(dict(kept_reads=kept, kept_bases=kept_bases, dropped_reads=dropped,
                           contaminant_contigs=contigs), fh, indent=2)


if __name__ == "__main__":
    main()
