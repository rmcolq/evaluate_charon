"""Shared pieces of the paper analysis scripts (charon_scores.py, hall_fate.py, leak_references.py,
annotation_enrichment.py, identifying_content.py, and the band and group outputs of five_categories.py):

- the column names of the tables written by the paper-scores-pipeline branch (C1), all in SCORE_COLUMNS and FILES, so
  that a rename there is a change here only;
- sample groups (the first 10 HPRC samples, on which the low-complexity guard was tuned, against the later 20), so
  that every pooled output is given for each group as well as for all samples;
- quality and length bands;
- a stratified estimate (a random sample of reads per stratum, scaled to the stratum's population), with intervals;
- loading a method's per-read table with its five categories.
"""
import math
import os

import numpy as np
import pandas as pd

import five_categories as fc
from bands_groups import (GROUP_ALL, LENGTH_EDGES, QUALITY_EDGES, add_bands, add_group_args, band,  # noqa: F401
                          band_order, group_views, load_groups)
from tables import read_table, table_path

# ---------------------------------------------------------------------------------------------------------------------
# Columns and files of the paper-scores-pipeline branch (C1), as fixed in its interface of 2026-12-11
# (charon_docs/notes/paper-scores-pipeline_columns.md). The left side is the name used here, the right side the
# column; SCORE_FALLBACKS lists older or alternative names tried in turn (older runs, host-only index).
SCORE_COLUMNS = {
    "read_id": "read_id",
    "status": "status",                          # Charon: C, U, F
    "call": "call",                              # human, microbial, unclassified, filtered (non_host = microbial)
    "classification": "classification",          # older tables: human, microbial ("" for U and F)
    "confidence": "confidence",
    "compression": "compression",                # Charon's own read compression (the guard's input)
    "p_human": "p_human",
    "p_microbial": "p_microbial",
    "human_prop": "human_prop",
    "microbial_prop": "microbial_prop",
    "human_unique_prop": "human_unique_prop",
    "microbial_unique_prop": "microbial_unique_prop",
    "uncalled_reason": "uncalled_reason",        # guard / low_confidence for U reads; recomputed when missing
    "confidence_band": "confidence_band",        # conf0-2, conf2-4, conf4-7, conf7+ (--uncalled_confidence_edges)
    "uncalled_sampled": "blast_sampled",         # in the stratified BLAST sample of uncalled reads
    "uncalled_stratum": "uncalled_stratum",      # <confidence_band>_<uncalled_reason>, empty when failing the filter
    "read_length": "read_length",
    "read_mean_q": "read_mean_q",
    "passes_filter": "passes_filter",
    "map_state": "map_state",
    "annotation_class": "annot_class",           # satellite, simple_repeat, other_repeat, unique; empty: no human aln
    "aligned_bases": "human_aln_length",
}
SCORE_FALLBACKS = {
    # a host-only index (Charon v1.1.9+) names its categories host / non_host
    "p_human": ["p_host"],
    "p_microbial": ["p_non_host"],
    "human_prop": ["host_prop"],
    "microbial_prop": ["non_host_prop"],
    "human_unique_prop": ["host_unique_prop"],
    "microbial_unique_prop": ["non_host_unique_prop"],
    "uncalled_stratum": ["blast_stratum"],
    "read_length": ["length"],
    "read_mean_q": ["mean_quality"],
    "annotation_class": ["human_aln_class"],
}
SCORE_FIELDS = ["confidence", "p_human", "p_microbial", "human_prop", "microbial_prop", "human_unique_prop",
                "microbial_unique_prop", "compression"]
# Per-read table kinds (<outdir>/<sample>/<sample>_<method>_<kind>.parquet or .csv.gz), first found used.
FILES = {
    "scores": ["scores", "calls", "leaks"],      # every Charon read (C1), else the older calls / leaks tables
    "uncalled": ["uncalled"],                    # every U read, with mapping, BLAST sample and annotation (C1)
    "uncalled_strata": "{sample}_{method}_uncalled_strata.csv",   # stratum, n_uncalled, n_reads (population), ...
    "annotation_background": os.path.join("annotation", "annotation_background.tsv"),   # under the outdir
}
# The methods, with nohuman's release 2 index as an extra method (C1; release 1 stays the main comparison)
METHODS = fc.METHODS + ["nohuman_r2"]
# Charon's calling threshold and its low-complexity guard (compression < 0.25 and microbial-unique share < 0.3,
# tuned on the first 10 HPRC samples; not final, user 2026-12-10). Command-line parameters of charon_scores.py.
DEFAULTS = {"charon_confidence": 7.0, "guard_compression": 0.25, "guard_microbial_unique": 0.3}
# ---------------------------------------------------------------------------------------------------------------------

def scol(df, name):
    for col in [SCORE_COLUMNS[name]] + SCORE_FALLBACKS.get(name, []):
        if col in df.columns:
            return col
    return None


def snum(df, name):
    col = scol(df, name)
    return pd.to_numeric(df[col], errors="coerce") if col else pd.Series(np.nan, index=df.index)


def stext(df, name):
    col = scol(df, name)
    return df[col].fillna("").astype(str) if col else pd.Series("", index=df.index)


def sflag(df, name):
    col = scol(df, name)
    if col is None:
        return pd.Series(False, index=df.index)
    v = df[col]
    if v.dtype == bool:
        return v
    return v.map(lambda x: str(x).strip().lower() in ("true", "1", "1.0", "yes") if x == x else False).astype(bool)


def strip_ids(ids):
    return ids.astype(str).str.replace(r"/[12]$", "", regex=True)


# ---------------------------------------------------------------------------------------------------------------------
# Stratified estimate

def stratified_estimate(sample, populations, masks, exact=None):
    """Scale a random sample per stratum to the strata's populations.

    sample: DataFrame of the sampled, assessed reads, with a "stratum" column. populations: {stratum: reads in the
    stratum}. masks: {name: boolean Series over sample} (e.g. one per category). exact: {name: count} known without
    sampling (e.g. non-human-contig reads), added to estimate and bounds.
    Returns {name: dict(estimate, lo, hi, lo_normal, hi_normal, unestimated)}: lo/hi sum the strata's Wilson bounds
    (conservative); lo_normal/hi_normal are the stratified normal approximation with the finite population correction;
    unestimated counts reads of strata with no assessed sampled read."""
    exact = exact or {}
    out = {}
    counts = sample.groupby("stratum").size() if len(sample) else pd.Series(dtype=int)
    for name, mask in masks.items():
        est = var = lo_sum = hi_sum = unest = 0.0
        hits = sample[mask].groupby("stratum").size() if len(sample) else pd.Series(dtype=int)
        for stratum, size in populations.items():
            n = int(counts.get(stratum, 0))
            if size <= 0:
                continue
            if n == 0:
                unest += size
                continue
            k = int(hits.get(stratum, 0))
            p = k / n
            lo, hi = fc.wilson(k, n)
            est += size * p
            lo_sum += size * lo
            hi_sum += size * hi
            fpc = (size - n) / (size - 1) if size > 1 else 0.0
            var += size * size * p * (1 - p) / n * max(fpc, 0.0)
        e = float(exact.get(name, 0))
        half = 1.96 * math.sqrt(var)
        out[name] = {"estimate": est + e, "lo": lo_sum + e, "hi": hi_sum + e,
                     "lo_normal": max(est - half, 0.0) + e, "hi_normal": est + half + e, "unestimated": unest}
    return out


# ---------------------------------------------------------------------------------------------------------------------
# Loading

CATEGORY_PARAMS = dict(min_cov=80, min_pident=90, ratio=1.1, min_mapq=10, min_aligned_prop=0.5, min_qual=7,
                       min_length=140)


def add_category_args(ap):
    g = ap.add_argument_group("five categories (as five_categories.py; used only where the tables lack the "
                              "pipeline's own columns)")
    g.add_argument("--min_blast_cov", type=float, default=80)
    g.add_argument("--min_blast_pident", type=float, default=90)
    g.add_argument("--bitscore_ratio", type=float, default=1.1)
    g.add_argument("--min_mapq", type=int, default=10)
    g.add_argument("--min_aligned_prop", type=float, default=0.5)
    g.add_argument("--min_qual", type=float, default=7)
    g.add_argument("--min_length", type=int, default=140)


def category_params(args):
    return dict(min_cov=args.min_blast_cov, min_pident=args.min_blast_pident, ratio=args.bitscore_ratio,
                min_mapq=args.min_mapq, min_aligned_prop=args.min_aligned_prop, min_qual=args.min_qual,
                min_length=args.min_length)


def load_kind(outdir, sample, method, kinds):
    for kind in kinds:
        path = table_path(outdir, sample, method, kind)
        if path is not None:
            df = read_table(path)
            df["read_id"] = strip_ids(df["read_id"])
            return df
    return None


def categorised_kept(outdir, sample, method, params=None, kinds=("leaks",)):
    """The reads a method kept, with five_categories.assign_categories, or None."""
    df = load_kind(outdir, sample, method, kinds)
    if df is None:
        return None
    df = fc.assign_categories(df, **(params or CATEGORY_PARAMS))
    return df[fc.kept(df)].copy()


def discover_samples(outdir):
    return fc.discover_samples(outdir)


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)
    return path
