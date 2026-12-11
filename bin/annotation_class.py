#!/usr/bin/env python3
"""Annotation class of a read's human alignment in T2T-CHM13: satellite, simple_repeat, other_repeat or unique.

  prepare: from the T2T RepeatMasker annotation (RepeatMasker .out, or a BED with the class in column 4) and the Cen/Sat
           annotation (BED), one table of non-overlapping intervals per class (<out>.tsv.gz: chrom, start, end, class;
           0-based, end exclusive) and the genome-wide background (<background>: class, bases, fraction of the human
           contigs of --ref_bed, unique included).

  annotation_class.py prepare --repeatmasker chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.out \
      --censat chm13v2.0_censat_v2.1.bed --ref_bed T2T_ref.bed --out annotation_classes.tsv.gz \
      --background annotation_background.tsv

Classes, with priority where annotations overlap (a base is in the first class that covers it):
- satellite: every Cen/Sat interval (satellite arrays, HORs, centromeric transition regions), and RepeatMasker class
  Satellite (e.g. Satellite/centr, Satellite/acro);
- simple_repeat: RepeatMasker Simple_repeat and Low_complexity;
- other_repeat: every other RepeatMasker class (LINE, SINE, LTR, DNA, rRNA, Unknown, ...);
- unique: bases in none of these.

Chromosome names may be chr1 ... chrM or the accessions of --ref_bed (NC_060925.1, ...); both are read as the short
name evaluate.py gives a human contig (chr1, ..., chrX, chrY, chrM). The read's side (annotate, used by evaluate.py and
uncalled.py) takes the best human alignment's contig name, 1-based start and 1-based inclusive end, and gives
annot_class (the class with the most bases of the span) and annot_<class>_prop for the three repeat classes.
"""
import argparse
import gzip
import re
import sys

import numpy as np
import pandas as pd

CLASSES = ["satellite", "simple_repeat", "other_repeat"]
ALL_CLASSES = CLASSES + ["unique"]
ANNOT_COLUMNS = ["annot_class"] + [f"annot_{c}_prop" for c in CLASSES]


def open_text(path):
    with open(path, "rb") as handle:
        gzipped = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gzipped else open(path)


def contig_names(ref_bed):
    """accession -> short name (chr1, chrM, ...) and short name -> length, from --ref_bed (as evaluate.load_ref_bed)."""
    names, lengths = {}, {}
    with open(ref_bed) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if not fields[0] or fields[0].startswith(("#", "track", "browser")):
                continue
            name = fields[3] if len(fields) > 3 else fields[0]
            chrom = re.search(r"chromosome (\w+)", name)
            short = f"chr{chrom.group(1)}" if chrom else ("chrM" if "mitochondri" in name else fields[0])
            names[fields[0]] = short
            lengths[short] = lengths.get(short, 0) + int(fields[2]) - int(fields[1])
    return names, lengths


def rm_class(repeat_class):
    """The class of a RepeatMasker class/family, e.g. Satellite/centr -> satellite."""
    top = repeat_class.split("/")[0]
    if top == "Satellite":
        return "satellite"
    if top in ("Simple_repeat", "Low_complexity"):
        return "simple_repeat"
    return "other_repeat"


def read_repeatmasker(path):
    """(chrom, start, end, class) from a RepeatMasker .out (columns: score div del ins query begin end (left) strand
    repeat class/family ...; 1-based inclusive) or a BED (0-based) whose column 4 is the class/family."""
    rows = []
    with open_text(path) as handle:
        for line in handle:
            fields = line.split()
            if not fields or line.startswith(("#", "track", "browser")):
                continue
            if len(fields) >= 11 and fields[0].replace(".", "", 1).isdigit() and fields[5].isdigit():
                rows.append((fields[4], int(fields[5]) - 1, int(fields[6]), rm_class(fields[10])))
            elif len(fields) >= 4 and fields[1].isdigit() and fields[2].isdigit():
                rows.append((fields[0], int(fields[1]), int(fields[2]), rm_class(fields[3])))
    return rows


def read_censat(path):
    rows = []
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or line.startswith(("#", "track", "browser")) or not fields[1].isdigit():
                continue
            rows.append((fields[0], int(fields[1]), int(fields[2]), "satellite"))
    return rows


def merge(intervals):
    """Sorted, merged [(start, end)]."""
    out = []
    for start, end in sorted(intervals):
        if out and start <= out[-1][1]:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return [(s, e) for s, e in out]


def subtract(intervals, taken):
    """intervals minus taken (both sorted and merged)."""
    out, j = [], 0
    for start, end in intervals:
        while j < len(taken) and taken[j][1] <= start:
            j += 1
        k, cur = j, start
        while k < len(taken) and taken[k][0] < end:
            if taken[k][0] > cur:
                out.append((cur, taken[k][0]))
            cur = max(cur, taken[k][1])
            k += 1
        if cur < end:
            out.append((cur, end))
    return out


def flatten(rows, names):
    """{chrom: {class: [(start, end)]}}, non-overlapping across classes by priority. Contigs that are not human
    (not in --ref_bed, by accession or short name) are dropped."""
    shorts = set(names.values())
    by_chrom = {}
    for chrom, start, end, cls in rows:
        chrom = names.get(chrom, chrom)
        if chrom not in shorts or end <= start:
            continue
        by_chrom.setdefault(chrom, {}).setdefault(cls, []).append((start, end))
    out = {}
    for chrom, classes in by_chrom.items():
        taken, out[chrom] = [], {}
        for cls in CLASSES:
            own = subtract(merge(classes.get(cls, [])), taken)
            out[chrom][cls] = own
            taken = merge(taken + own)
    return out


def cmd_prepare(args):
    names, lengths = contig_names(args.ref_bed)
    rows = []
    if args.repeatmasker:
        rows += read_repeatmasker(args.repeatmasker)
    if args.censat:
        rows += read_censat(args.censat)
    flat = flatten(rows, names)
    bases = {cls: 0 for cls in CLASSES}
    with gzip.open(args.out, "wt") as out:
        out.write("chrom\tstart\tend\tclass\n")
        for chrom in sorted(flat):
            for cls in CLASSES:
                for start, end in flat[chrom][cls]:
                    out.write(f"{chrom}\t{start}\t{end}\t{cls}\n")
                    bases[cls] += end - start
    total = sum(lengths.values())
    bases["unique"] = total - sum(bases[c] for c in CLASSES)
    pd.DataFrame([{"class": c, "bases": bases[c], "fraction": bases[c] / total if total else None}
                  for c in ALL_CLASSES]).to_csv(args.background, sep="\t", index=False)
    sys.stderr.write(f"{len(rows)} annotation intervals; background: {bases}\n")


def load_classes(path):
    """{(chrom, class): (starts, ends, cumulative lengths)} from prepare's table, or None without one."""
    if path is None or path.endswith("NO_FILE"):
        return None
    df = pd.read_csv(path, sep="\t", dtype={"chrom": str})
    out = {}
    for (chrom, cls), g in df.groupby(["chrom", "class"], sort=False):
        g = g.sort_values("start")
        starts, ends = g["start"].to_numpy(np.int64), g["end"].to_numpy(np.int64)
        out[(chrom, cls)] = (starts, ends, np.concatenate([[0], np.cumsum(ends - starts)]))
    return out


def covered(starts, ends, cum, x):
    """Bases of the (sorted, non-overlapping) intervals below each position x."""
    k = np.searchsorted(ends, x, side="right")
    inside = (k < len(starts)) & (starts[np.minimum(k, len(starts) - 1)] < x)
    partial = np.where(inside, x - starts[np.minimum(k, len(starts) - 1)], 0)
    return cum[k] + partial


def annotate(df, classes, chrom_col="human_aln_ref_name", start_col="human_aln_pos", end_col="human_aln_end"):
    """Add annot_class and annot_<class>_prop for the reads with a human alignment (empty for the others, and for every
    read without an annotation)."""
    for column in ANNOT_COLUMNS:
        df[column] = np.nan if column != "annot_class" else None
    df["annot_class"] = df["annot_class"].astype(object)
    if classes is None or df.empty or chrom_col not in df.columns:
        return df
    start = pd.to_numeric(df[start_col], errors="coerce") - 1
    end = pd.to_numeric(df[end_col], errors="coerce")
    has = start.notna() & end.notna() & (end > start)
    span = (end - start).where(has)
    props = {cls: pd.Series(np.nan, index=df.index) for cls in CLASSES}
    for chrom, idx in df[has].groupby(chrom_col).groups.items():
        s, e = start[idx].to_numpy(np.int64), end[idx].to_numpy(np.int64)
        for cls in CLASSES:
            if (chrom, cls) in classes:
                starts, ends, cum = classes[(chrom, cls)]
                bases = covered(starts, ends, cum, e) - covered(starts, ends, cum, s)
            else:
                bases = np.zeros(len(idx))
            props[cls][idx] = bases / (e - s)
    for cls in CLASSES:
        df[f"annot_{cls}_prop"] = props[cls]
    table = pd.DataFrame({cls: props[cls] for cls in CLASSES})
    table["unique"] = 1 - table[CLASSES].sum(axis=1)
    best = table[ALL_CLASSES].idxmax(axis=1).where(has)
    df["annot_class"] = best.astype(object).where(has, None)
    return df


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--repeatmasker", default=None)
    p.add_argument("--censat", default=None)
    p.add_argument("--ref_bed", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--background", required=True)
    args = parser.parse_args()
    for name in ("repeatmasker", "censat"):
        if getattr(args, name) and getattr(args, name).endswith("NO_FILE"):
            setattr(args, name, None)
    cmd_prepare(args)


if __name__ == "__main__":
    main()
