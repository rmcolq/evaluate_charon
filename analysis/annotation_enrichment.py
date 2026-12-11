#!/usr/bin/env python3
"""Where the human reads that remain fall in the genome: annotation class against the genome background (paper
Fig. 3b; Methods 10).

For every read a method kept that passes the filter and is possible human (strong human, weak human, cannot exclude),
the class of its best human alignment in T2T-CHM13: satellite, simple_repeat, other_repeat or unique.
The class is the pipeline's annot_class (SCORE_COLUMNS["annotation_class"] in paper_common.py: the class with the
most bases of the best human alignment's span, satellite > simple_repeat > other_repeat where annotations overlap);
classify() also maps raw RepeatMasker or censat names. A human-aligned read with an empty class is "unannotated" (the
run had no annotation inputs) and is left out of the fractions. Reads with no T2T alignment (map_state unmapped:
donor-specific sequence, assigned by BLAST alone) are their own bar, t2t_unmapped, as a fraction of all the reads.

Genome background, the fraction of T2T in each class: the pipeline's <outdir>/annotation/annotation_background.tsv
(class, bases, fraction) by default; or --background_tsv (class<TAB>bases); or computed from --annotation_bed (class
name in --bed_class_column) and --genome_fai, giving overlapping annotations the class first in CLASSES and calling
the rest unique.

Outputs, in --results:
  annotation_enrichment.tsv  per group (all, and --sample_groups / --first_group_size), method (each, and "any" = one
                             row per read), category (possible_human, confirmed_human and each leak category) and
                             class: reads, their aligned bases, the fraction of the annotated reads in the class (95%
                             Wilson), the genome fraction and the enrichment (fraction / genome fraction, with the
                             interval's bounds divided likewise); t2t_unmapped as a fraction of all the reads
  annotation_background.tsv  the background used

  analysis/annotation_enrichment.py --outdir out_hprc --annotation_bed chm13v2.0_rmsk_censat.bed \\
      --genome_fai chm13v2.0.fa.fai --first_group_size 10 --results results/annotation_enrichment
"""
import argparse
import os

import numpy as np
import pandas as pd

import five_categories as fc
import paper_common as pc

CLASSES = ["satellite", "simple_repeat", "other_repeat", "unique"]     # as the pipeline's annot_class
UNMAPPED = "t2t_unmapped"
UNANNOTATED = "unannotated"     # a human alignment with an empty annot_class: the run had no annotation inputs
SATELLITE_WORDS = ("satellite", "censat", "hsat", "bsat", "gsat", "hor", "ct_", "mon", "dhor", "cenp", "centr",
                   "acro", "rdna", "sst1", "alr")
SIMPLE_WORDS = ("simple_repeat", "low_complexity", "simple", "low_compl", "(")
CATEGORY_SETS = {"possible_human": fc.LEAK_CATEGORIES, "confirmed_human": ["strong_human"],
                 **{c: [c] for c in fc.LEAK_CATEGORIES if c != "strong_human"}}


def classify(name):
    """One of CLASSES from an annotation name: our own class names as they are; RepeatMasker Satellite* and T2T
    censat names (hsat, bsat, HOR, ct, ...) satellite; Simple_repeat, Low_complexity and (CAG)n-style names
    simple_repeat; any other name other_repeat; empty unique."""
    if name is None or name != name:
        return "unique"
    n = str(name).strip().lower()
    if n in ("", "nan", "none", ".", "unique"):
        return "unique"
    if n in CLASSES:
        return n
    if n.startswith(SATELLITE_WORDS):
        return "satellite"
    if n.startswith(SIMPLE_WORDS) or n.endswith(")n"):
        return "simple_repeat"
    return "other_repeat"


def _merged_length(starts, ends):
    """Total length of the union of half-open intervals."""
    if len(starts) == 0:
        return 0
    order = np.argsort(starts, kind="stable")
    s, e = np.asarray(starts)[order], np.asarray(ends)[order]
    run_end = np.maximum.accumulate(e)
    new = np.ones(len(s), dtype=bool)
    new[1:] = s[1:] > run_end[:-1]
    group = np.cumsum(new) - 1
    gs = s[new]
    ge = np.zeros(group.max() + 1, dtype=np.int64)
    np.maximum.at(ge, group, e)
    return int((ge - gs).sum())


def background_from_bed(bed, genome_sizes):
    """{class: bases} from a BED DataFrame (chrom, start, end, class) and {chrom: length}; overlaps go to the class
    first in CLASSES, the rest of the genome is unique."""
    out = {c: 0 for c in CLASSES}
    for chrom, length in genome_sizes.items():
        b = bed[bed["chrom"] == chrom]
        covered_s, covered_e = np.array([], dtype=np.int64), np.array([], dtype=np.int64)
        covered = 0
        for c in CLASSES[:-1]:
            sub = b[b["class"] == c]
            s = np.concatenate([covered_s, sub["start"].to_numpy(np.int64)])
            e = np.concatenate([covered_e, sub["end"].to_numpy(np.int64)])
            total = _merged_length(s, e)
            out[c] += total - covered
            covered, covered_s, covered_e = total, s, e
        out["unique"] += int(length) - covered
    return out


def load_background(args):
    """{class: bases}: --background_tsv, else the pipeline's <outdir>/annotation/annotation_background.tsv (class,
    bases, fraction), else computed from --annotation_bed and --genome_fai; None without any."""
    path = args.background_tsv
    if not path and not args.annotation_bed:
        default = os.path.join(args.outdir, pc.FILES["annotation_background"])
        path = default if os.path.exists(default) else None
    if path:
        t = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["class", "bases"], comment="#")
        t = t[pd.to_numeric(t["bases"], errors="coerce").notna()]
        bg = {c: 0 for c in CLASSES}
        for c, b in zip(t["class"], t["bases"]):
            bg[classify(c)] += int(float(b))
        return bg
    if args.annotation_bed and args.genome_fai:
        col = args.bed_class_column - 1
        bed = pd.read_csv(args.annotation_bed, sep="\t", header=None, comment="#", usecols=[0, 1, 2, col],
                          dtype={0: str})
        bed.columns = ["chrom", "start", "end", "name"]
        bed = bed[~bed["chrom"].astype(str).str.startswith(("track", "browser"))]
        bed["start"], bed["end"] = bed["start"].astype(np.int64), bed["end"].astype(np.int64)
        bed["class"] = bed["name"].map(classify)
        fai = pd.read_csv(args.genome_fai, sep="\t", header=None, usecols=[0, 1], names=["chrom", "length"],
                          dtype={0: str})
        return background_from_bed(bed, dict(zip(fai["chrom"], fai["length"])))
    return None


def read_classes(df):
    """Class of each read of a categorised per-read table: t2t_unmapped for unmapped reads (no T2T alignment), else
    the pipeline's annot_class (classify() maps raw names), "unannotated" where it is empty (the run had no
    annotation inputs)."""
    col = pc.scol(df, "annotation_class")
    raw = df[col].fillna("").astype(str).str.strip() if col else pd.Series("", index=df.index)
    cls = raw.map(classify).where(raw != "", UNANNOTATED)
    return cls.where(df["map_state"] != "unmapped", UNMAPPED)


def class_reads(sample, tables):
    frames = []
    for method, df in tables.items():
        if df is None:
            continue
        d = df[df["passes_filter"] & df["category"].isin(fc.LEAK_CATEGORIES)]
        if d.empty:
            continue
        frames.append(pd.DataFrame({"sample": sample, "method": method, "read_id": d[fc.COLUMNS["read_id"]].values,
                                    "category": d["category"].values, "map_state": d["map_state"].values,
                                    "annotation_class": read_classes(d).values,
                                    "aligned_bases": pc.snum(d, "aligned_bases").values}))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def enrichment(reads, background, groups):
    rows = []
    if reads.empty:
        return pd.DataFrame(rows)
    total_bg = sum(background.values()) if background else 0
    for gname, g in pc.group_views(reads, groups):
        methods = [(m, h) for m, h in g.groupby("method", sort=False)] + [("any", g.drop_duplicates(["sample", "read_id"]))]
        for method, h in methods:
            for set_name, cats in CATEGORY_SETS.items():
                c = h[h["category"].isin(cats)]
                if c.empty:
                    continue
                mapped = c[~c["annotation_class"].isin([UNMAPPED, UNANNOTATED])]
                n_all, n_mapped = len(c), len(mapped)
                for cls in CLASSES + [UNANNOTATED, UNMAPPED]:
                    in_cls = c[c["annotation_class"] == cls]
                    k = len(in_cls)
                    n = n_mapped if cls in CLASSES else n_all
                    frac = k / n if n else np.nan
                    lo, hi = fc.wilson(k, n) if n else (np.nan, np.nan)
                    gf = background.get(cls, np.nan) / total_bg if (background and cls in CLASSES and total_bg) \
                        else np.nan
                    rows.append({"group": gname, "method": method, "category": set_name, "annotation_class": cls,
                                 "n_reads": k, "denominator": n, "denominator_kind": "annotated" if cls in CLASSES else "all",
                                 "aligned_bases": float(pd.to_numeric(in_cls["aligned_bases"], errors="coerce").sum()),
                                 "fraction": frac, "fraction_lo": lo, "fraction_hi": hi, "genome_fraction": gf,
                                 "enrichment": frac / gf if gf and gf == gf else np.nan,
                                 "enrichment_lo": lo / gf if gf and gf == gf else np.nan,
                                 "enrichment_hi": hi / gf if gf and gf == gf else np.nan})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=pc.METHODS)
    ap.add_argument("--background_tsv", help="class<TAB>bases (any class names; classify() maps them)")
    ap.add_argument("--annotation_bed", help="T2T-CHM13 annotation BED (RepeatMasker and/or censat)")
    ap.add_argument("--bed_class_column", type=int, default=4, help="1-based column of the class name (default 4)")
    ap.add_argument("--genome_fai", help="the reference's .fai, for the genome size and the unique class")
    ap.add_argument("--results", default="results/annotation_enrichment")
    pc.add_group_args(ap)
    pc.add_category_args(ap)
    args = ap.parse_args(argv)
    results = pc.ensure_dir(args.results)
    background = load_background(args)
    if background is None:
        print("no --background_tsv or --annotation_bed/--genome_fai: genome fractions and enrichment left empty")
    else:
        pd.DataFrame({"annotation_class": list(background), "bases": list(background.values())}) \
            .to_csv(os.path.join(results, "annotation_background.tsv"), sep="\t", index=False)
    params = pc.category_params(args)
    samples = args.samples or pc.discover_samples(args.outdir)
    groups = pc.load_groups(args, samples)
    frames = []
    for sample in samples:
        tables = {m: pc.categorised_kept(args.outdir, sample, m, params) for m in args.methods}
        f = class_reads(sample, tables)
        if len(f):
            frames.append(f)
    reads = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    enrichment(reads, background, groups).to_csv(os.path.join(results, "annotation_enrichment.tsv"), sep="\t",
                                                 index=False)
    print(f"wrote {results}")


if __name__ == "__main__":
    main()
