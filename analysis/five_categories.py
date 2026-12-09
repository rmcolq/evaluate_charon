#!/usr/bin/env python3
"""Put every read a method kept into one of five categories, from its minimap2 mapping and its BLAST search.

The categories, from most to least human (the rules are the "Binning rule: five categories" table of the paper plan):

  strong_human      a BLAST human hit passing --min_blast_cov and --min_blast_pident, with a human bitscore at least
                    --bitscore_ratio times the best non-human one (or no non-human hit), in a read with a good human
                    alignment (leak tier 4) or with no usable human alignment (tier 1a = 2)
  weak_human        a good human alignment with no confirming BLAST hit (no hit, a hit below the thresholds, or the
                    ratio test failed); or no usable human alignment and a human hit at least as strong as any
                    non-human hit that fails a strong-human test
  cannot_exclude    no usable human alignment and no BLAST hit, or only a human hit below the thresholds; or a good
                    human alignment whose best non-human BLAST hit is higher than the human one (or the only hit)
  weak_non_human    no usable human alignment, and a non-human hit with a higher bitscore than the human hit
  strong_non_human  maps to a non-human contig of the reference (EBV, fungi, Mycoplasma; not BLASTed), or no usable
                    human alignment and only non-human BLAST hits
  not_assessed      no BLAST result (not searched, or the search failed), or a read failing --min_qual or --min_length
                    which is not in the random BLAST sample of filtered reads

"No usable human alignment" means unmapped, or a human alignment failing tier 2 (--min_mapq, --min_aligned_prop):
such a read is treated as unmapped. A read with both a human and a non-human alignment (map_state "both") is binned
by its human alignment, as a good or a weak one; those reads are counted separately in the combinations table.
Ties of bitscore go to the human side (see HUMAN_WINS_TIES).

Inputs are the per-read tables the pipeline writes, <outdir>/<sample>/<sample>_<method>_<kind>.parquet or .csv.gz
(tables.py): "leaks" (every read a method kept, with its mapping and BLAST columns) and "calls" (every read, with its
call, length, quality and complexity). The column names this script expects are all in COLUMNS below.

Outputs, in --results:

  categories_per_sample.tsv   per sample, method and category: reads, reads per million input reads, human bases
                              and bases per Gb of input. Reads passing the filter only; the filtered reads are one
                              more row, not_assessed_filtered. Also the two headline sums, possible_human (strong +
                              weak + cannot exclude) and confirmed_human (strong).
  categories_pooled.tsv       the same per method over all samples, with 95% Wilson intervals on the rates per
                              million and the per-sample median and range
  combinations.tsv            per sample and method, the reads in each map_state x BLAST state x rule, with the
                              category, so that any combination the rules do not expect shows as a count
  filtered_extrapolation.tsv  the reads failing the filter, per stratum: the BLAST sample's categories scaled to the
                              stratum size, with 95% intervals; then summed per sample and method (stratum "all")
  disagreements/<sample>_disagreements.tsv.gz
                              with --truth_tsv or --truth_all_human: one row per read on which at least one method
                              disagrees with the truth (a human read kept, a microbial read not kept)
  leak_overlap_upset.tsv      per sample (and pooled, sample "all") and category, the number of leaked reads (kept,
                              passing the filter, in strong human, weak human or cannot exclude) for each set of
                              methods that kept them: one boolean column per method, ready for an UpSet plot
  leak_overlap_profiles.tsv   length, quality and complexity of the reads leaked by every method and of those leaked
                              by one method only, per sample, pooled, and per category
  leak_overlap_reads.tsv.gz   every leaked read, with the methods that leaked it and its profile

  analysis/five_categories.py --outdir out --samples S1 S2 --methods charon deacon deacon_sensitive nohuman \\
      --results results/five_categories
  analysis/five_categories.py --outdir out --samples artificial_ont --truth_tsv read2truth.ont.tsv \\
      --truth_curated_tsv read2truth.ont.curated.tsv --results results/five_categories_hall
"""
import argparse
import math
import os

import numpy as np
import pandas as pd

from tables import read_table, table_path

# ---------------------------------------------------------------------------------------------------------------------
# Column names of the per-read tables. The left side is the name used in this script, the right side the column in the
# pipeline's tables. Columns marked (A) are added by the paper-blast-scope branch of the pipeline; until a run has
# them, they are derived from older columns (see derive_columns) and the read_quals cutoffs.
COLUMNS = {
    "read_id": "read_id",
    "classification": "classification",        # microbial = kept
    "status": "status",                        # C, U, F
    "map_state": "map_state",                  # (A) human_good, human_weak, non_human, unmapped, both
    "passes_filter": "passes_filter",          # (A) passes --min_eval_qual and --min_eval_length
    "blast_searched": "blast_searched",        # the search of this read finished
    "blast_failed": "blast_failed",            # the search of this read failed
    "blast_nonhuman_run": "blast_nonhuman_run",  # the read was compared with non-human sequence (--blast_nonhuman)
    "blast_sampled": "blast_sampled",          # (A) in the random BLAST sample of the filtered reads
    "blast_stratum": "blast_stratum",          # (A) the stratum of that sample (quality/length band)
    "human_bitscore": "human_bitscore",
    "human_qcov": "human_qcov",
    "human_pident": "human_pident",
    "human_subject": "human_accs",             # accession:start-end of the human hits
    "nonhuman_bitscore": "nonhuman_bitscore",
    "nonhuman_qcov": "nonhuman_qcov",
    "nonhuman_pident": "nonhuman_pident",
    "nonhuman_taxid": "nonhuman_taxid",
    "nonhuman_name": "nonhuman_name",
    "nonhuman_subject": "nonhuman_subject",    # (A, if available) accession of the best non-human hit
    "blast_any_hit": "blast_any_hit",          # (A) any BLAST hit; else derived from the bitscores
    "read_length": "read_length",
    "read_mean_q": "read_mean_q",
    "read_compression": "read_compression",
    # minimap2: the primary alignment (existing columns)
    "unmapped": "unmapped",
    "ref": "ref",
    "ref_name": "ref_name",                    # chrN for human contigs, EBV, or non-human
    "pos": "pos",
    "mapq": "mapq",
    "identity": "identity",
    "query_start": "query_start",
    "query_end": "query_end",
    "seq_length": "seq_length",
    "total_aligned_prop": "total_aligned_prop",
    "leak_tier": "leak_tier",
    # minimap2: the best human and the best non-human alignment, each (A, if available; else from the primary one)
    "human_aln_ref": "human_aln_ref",
    "human_aln_pos": "human_aln_pos",
    "human_aln_mapq": "human_aln_mapq",
    "human_aln_length": "human_aln_length",    # aligned bases of the read
    "human_aln_prop": "human_aln_prop",        # aligned proportion (primary plus supplementary)
    "human_aln_identity": "human_aln_identity",
    "human_aln_tier2": "human_aln_tier2",      # the human alignment passes tier 2
    "nonhuman_aln_ref": "nonhuman_aln_ref",
    "nonhuman_aln_pos": "nonhuman_aln_pos",
    "nonhuman_aln_mapq": "nonhuman_aln_mapq",
    "nonhuman_aln_length": "nonhuman_aln_length",
    "nonhuman_aln_prop": "nonhuman_aln_prop",
    "nonhuman_aln_identity": "nonhuman_aln_identity",
    "primary_aln": "primary_aln",              # human or non_human: which of the two is minimap2's primary
}
# ---------------------------------------------------------------------------------------------------------------------

CATEGORIES = ["strong_human", "weak_human", "cannot_exclude", "weak_non_human", "strong_non_human", "not_assessed"]
LEAK_CATEGORIES = ["strong_human", "weak_human", "cannot_exclude"]
MAP_STATES = ["human_good", "human_weak", "non_human", "unmapped", "both"]
METHODS = ["charon", "deacon", "deacon_sensitive", "nohuman"]
# A bitscore tie between the best human and the best non-human hit counts for the human side: an unmapped read is weak
# human, and a read with a good human alignment is not "non-human higher". (Equal bitscores mean the same sequence is
# in both databases, e.g. human contamination in a microbial assembly.)
HUMAN_WINS_TIES = True
NON_HUMAN_REF_NAMES = {"EBV", "non-human"}


def wilson(k, n, z=1.96):
    """95% Wilson interval for k successes in n trials."""
    if n is None or n == 0 or k != k:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(max(p * (1 - p) / n + z * z / (4 * n * n), 0.0))
    return max(0.0, (c - h) / d), min(1.0, (c + h) / d)


def flag(df, name, default=False):
    """A True/False column (missing values False), or default where the table does not have it."""
    col = COLUMNS[name]
    if col not in df.columns:
        return pd.Series(default, index=df.index)
    values = df[col]
    if values.dtype == bool:
        return values
    if values.dtype == object:
        return values.map(lambda v: str(v).strip().lower() in ("true", "1", "1.0", "yes") if v == v else False) \
            .astype(bool)
    return pd.to_numeric(values, errors="coerce").fillna(0).astype(bool)


def num(df, name):
    col = COLUMNS[name]
    if col not in df.columns:
        return pd.Series(np.nan, index=df.index)
    return pd.to_numeric(df[col], errors="coerce")


def text(df, name):
    col = COLUMNS[name]
    if col not in df.columns:
        return pd.Series("", index=df.index)
    return df[col].fillna("").astype(str)


# ---------------------------------------------------------------------------------------------------------------------
# Read state

def derive_map_state(df, min_mapq, min_aligned_prop):
    """The read's mapping state (COLUMNS["map_state"] if the table has it). Without it, from the primary alignment: a
    non-human contig is non_human, a human contig passing tier 2 (MAPQ and aligned proportion) human_good, any other
    human alignment human_weak, no alignment unmapped. "both" cannot be told from the primary alignment alone."""
    col = COLUMNS["map_state"]
    if col in df.columns:
        return df[col].fillna("unmapped").astype(str)
    ref_name = text(df, "ref_name")
    unmapped = flag(df, "unmapped") | (text(df, "ref") == "")
    non_human = ref_name.isin(NON_HUMAN_REF_NAMES)
    good = (num(df, "mapq") >= min_mapq) & (num(df, "total_aligned_prop") >= min_aligned_prop)
    state = pd.Series("human_weak", index=df.index)
    state[good] = "human_good"
    state[non_human] = "non_human"
    state[unmapped] = "unmapped"
    return state


def human_alignment_good(df, map_state, min_mapq, min_aligned_prop):
    """Whether the read's human alignment passes tier 2. For map_state human_good/human_weak this is the state; for
    "both" it is COLUMNS["human_aln_tier2"], else the human alignment's MAPQ and aligned proportion, else (no human
    alignment columns) whether the primary alignment is human and passes tier 2 (leak tier 2)."""
    good = map_state == "human_good"
    both = map_state == "both"
    if both.any():
        if COLUMNS["human_aln_tier2"] in df.columns:
            both_good = flag(df, "human_aln_tier2")
        elif COLUMNS["human_aln_mapq"] in df.columns:
            both_good = (num(df, "human_aln_mapq") >= min_mapq) & (num(df, "human_aln_prop") >= min_aligned_prop)
        else:
            both_good = num(df, "leak_tier").fillna(0) >= 2
        good = good | (both & both_good)
    return good


def blast_state(df, min_cov, min_pident, ratio):
    """The BLAST state of each read, as in the plan's table:
    B0 not searched or failed; B1 searched, no hit; B2 human hit only, passing coverage and identity; B3 human hit only,
    below them; B4 both, human at least R times the non-human bitscore; B5 both, within a factor R; B6 both, non-human at
    least R times the human; B7 non-human hits only."""
    searched = flag(df, "blast_searched") & ~flag(df, "blast_failed")
    h, n = num(df, "human_bitscore"), num(df, "nonhuman_bitscore")
    has_h, has_n = h.notna(), n.notna()
    good = has_h & (num(df, "human_qcov") >= min_cov) & (num(df, "human_pident") >= min_pident)
    state = pd.Series("B1", index=df.index)
    state[has_h & ~has_n & good] = "B2"
    state[has_h & ~has_n & ~good] = "B3"
    both = has_h & has_n
    state[both] = "B5"
    state[both & (n >= ratio * h)] = "B6"
    state[both & (h >= ratio * n)] = "B4"
    state[~has_h & has_n] = "B7"
    state[~searched] = "B0"
    return state


def assign_categories(df, min_cov=80, min_pident=90, ratio=1.1, min_mapq=10, min_aligned_prop=0.5,
                      min_qual=7, min_length=140):
    """Add map_state, blast_state, passes_filter, sampled, category, rule and not_assessed_reason to a per-read table.

    rule names the row of the plan's table that decided the read: M1 (good human alignment), M3 (non-human contig) or
    M4 (unmapped, or a weak human alignment treated as unmapped), then the BLAST case."""
    out = df.copy()
    map_state = derive_map_state(df, min_mapq, min_aligned_prop)
    bstate = blast_state(df, min_cov, min_pident, ratio)
    h, n = num(df, "human_bitscore"), num(df, "nonhuman_bitscore")
    has_h, has_n = h.notna(), n.notna()
    searched = bstate != "B0"
    good_hit = has_h & (num(df, "human_qcov") >= min_cov) & (num(df, "human_pident") >= min_pident)
    # human-specific: compared with non-human sequence, and no non-human hit or human >= R x non-human (leak tier 4)
    specific = flag(df, "blast_nonhuman_run", default=True) & (~has_n | (h >= ratio * n))
    strong = searched & good_hit & specific
    human_ge = (h >= n) if HUMAN_WINS_TIES else (h > n)    # with both hits
    nonhuman_higher = has_n & (~has_h | ~human_ge)

    m1 = human_alignment_good(df, map_state, min_mapq, min_aligned_prop) & (map_state != "non_human")
    m3 = map_state == "non_human"
    m4 = ~m1 & ~m3      # unmapped, weak human alignment, or "both" with a weak human alignment

    category = pd.Series("", index=df.index, dtype=object)
    rule = pd.Series("", index=df.index, dtype=object)

    def put(mask, cat, name):
        todo = mask & (category == "")
        category[todo] = cat
        rule[todo] = name

    put(m3, "strong_non_human", "M3:non_human_contig")
    # M1: a good human alignment
    put(m1 & ~searched, "not_assessed", "M1:B0")
    put(m1 & strong, "strong_human", "M1:strong")
    put(m1 & has_n & ~has_h, "cannot_exclude", "M1:non_human_only")
    put(m1 & nonhuman_higher, "cannot_exclude", "M1:non_human_higher")
    put(m1 & ~has_h, "weak_human", "M1:no_hit")
    put(m1 & ~good_hit, "weak_human", "M1:human_below_thresholds")
    put(m1, "weak_human", "M1:ratio_failed")
    # M4: unmapped, or a weak human alignment
    put(m4 & ~searched, "not_assessed", "M4:B0")
    put(m4 & ~has_h & ~has_n, "cannot_exclude", "M4:no_hit")
    put(m4 & ~has_h & has_n, "strong_non_human", "M4:non_human_only")
    put(m4 & strong, "strong_human", "M4:strong")
    put(m4 & has_h & ~has_n & ~good_hit, "cannot_exclude", "M4:human_below_thresholds_only")
    put(m4 & has_h & has_n & ~human_ge, "weak_non_human", "M4:non_human_higher")
    put(m4 & has_h, "weak_human", "M4:human_higher_not_strong")

    # the filter: reads failing it are categorised only if in the random BLAST sample of filtered reads
    if COLUMNS["passes_filter"] in df.columns:
        passes = flag(df, "passes_filter")
    elif COLUMNS["read_mean_q"] in df.columns and COLUMNS["read_length"] in df.columns:
        passes = (num(df, "read_mean_q") >= min_qual) & (num(df, "read_length") >= min_length)
    else:
        passes = pd.Series(True, index=df.index)
    sampled = flag(df, "blast_sampled") & ~passes
    reason = pd.Series("", index=df.index, dtype=object)
    reason[category == "not_assessed"] = np.where(flag(df, "blast_failed")[category == "not_assessed"],
                                                  "blast_failed", "not_searched")
    filtered_out = ~passes & ~sampled & ~m3
    # a filtered read keeps its own category in category_if_searched (e.g. a non-human mapping), for inspection
    out["category_if_searched"] = category.copy()
    category[filtered_out] = "not_assessed"
    reason[filtered_out] = "filtered"

    out["map_state"] = map_state
    out["blast_state"] = bstate
    out["passes_filter"] = passes
    out["sampled"] = sampled
    out["category"] = category
    out["rule"] = rule
    out["not_assessed_reason"] = reason
    return out


def kept(df):
    return df[COLUMNS["classification"]].fillna("").astype(str) == "microbial"


# ---------------------------------------------------------------------------------------------------------------------
# Reading

def load_method(outdir, sample, method, kinds=("leaks",)):
    """The per-read table of one sample and method (the first kind found), or None."""
    for kind in kinds:
        path = table_path(outdir, sample, method, kind)
        if path is not None:
            df = read_table(path)
            df[COLUMNS["read_id"]] = df[COLUMNS["read_id"]].astype(str).str.replace(r"/[12]$", "", regex=True)
            return df
    return None


def load_denominators(outdir, sample, method, calls):
    """Input reads and bases of a sample (all reads, and those passing the filter): num_reads[_pass] from the
    summary when there is one, else the reads of the calls table; bases from the calls table's read_length (reads
    missing from a method's output have no length there, so the bases may be a slight undercount)."""
    out = {"n_input_reads": np.nan, "n_input_reads_pass": np.nan, "input_bases": np.nan, "input_bases_pass": np.nan}
    summary = os.path.join(outdir, sample, f"{sample}_{method}_summary.csv")
    if os.path.exists(summary):
        row = pd.read_csv(summary).iloc[0]
        out["n_input_reads"] = row.get(f"num_reads_{method}", np.nan)
        out["input_bases"] = row.get(f"num_bases_{method}", np.nan)
        # the summary's _pass view counts only if the run used the same cutoffs
        if row.get("eval_min_qual") == _CUTOFFS["min_qual"] and row.get("eval_min_length") == _CUTOFFS["min_length"]:
            out["n_input_reads_pass"] = row.get(f"num_reads_pass_{method}", np.nan)
            out["input_bases_pass"] = row.get(f"num_bases_pass_{method}", np.nan)
    if calls is not None:
        if out["n_input_reads"] != out["n_input_reads"]:
            out["n_input_reads"] = len(calls)
        if COLUMNS["read_length"] in calls.columns:
            length = num(calls, "read_length")
            if out["input_bases"] != out["input_bases"]:
                out["input_bases"] = float(length.sum())
            if COLUMNS["read_mean_q"] in calls.columns:
                passing = passes_cutoffs(calls)
                if out["n_input_reads_pass"] != out["n_input_reads_pass"]:
                    out["n_input_reads_pass"] = int(passing.sum())
                if out["input_bases_pass"] != out["input_bases_pass"]:
                    out["input_bases_pass"] = float(length[passing].sum())
    return out


_CUTOFFS = {"min_qual": 7, "min_length": 140}


def passes_cutoffs(df):
    if COLUMNS["passes_filter"] in df.columns:
        return flag(df, "passes_filter")
    return (num(df, "read_mean_q") >= _CUTOFFS["min_qual"]) & (num(df, "read_length") >= _CUTOFFS["min_length"])


# ---------------------------------------------------------------------------------------------------------------------
# Counts

def count_categories(reads, sample, method, denominators):
    """Rows of categories_per_sample.tsv for one sample and method. reads: the kept reads with assign_categories."""
    passing = reads[reads["passes_filter"]]
    length = num(passing, "read_length")
    rows = []
    groups = [(c, passing["category"] == c) for c in CATEGORIES] + [
        ("not_assessed_filtered", None),
        ("possible_human", passing["category"].isin(LEAK_CATEGORIES)),
        ("confirmed_human", passing["category"] == "strong_human")]
    n_reads = denominators["n_input_reads"]
    bases = denominators["input_bases"]
    for name, mask in groups:
        if mask is None:
            filtered = reads[~reads["passes_filter"]]
            k, b = len(filtered), float(num(filtered, "read_length").sum())
        else:
            k, b = int(mask.sum()), float(length[mask].sum())
        rows.append({"sample": sample, "method": method, "category": name, "n_reads": k,
                     "per_million_reads": k / n_reads * 1e6 if n_reads else np.nan,
                     "bases": b, "bases_per_gb": b / bases * 1e9 if bases else np.nan,
                     "n_input_reads": n_reads, "input_bases": bases,
                     "n_input_reads_pass": denominators["n_input_reads_pass"],
                     "input_bases_pass": denominators["input_bases_pass"]})
    return rows


def pool(per_sample):
    """Per method and category, summed over samples, with Wilson intervals on the rate per million reads."""
    rows = []
    for (method, category), g in per_sample.groupby(["method", "category"], sort=False):
        k, n = g["n_reads"].sum(), g["n_input_reads"].sum()
        b, bases = g["bases"].sum(), g["input_bases"].sum()
        lo, hi = wilson(k, n)
        rows.append({"method": method, "category": category, "n_samples": len(g), "n_reads": int(k),
                     "n_input_reads": n, "per_million_reads": k / n * 1e6 if n else np.nan,
                     "per_million_lo": lo * 1e6, "per_million_hi": hi * 1e6,
                     "bases": b, "input_bases": bases, "bases_per_gb": b / bases * 1e9 if bases else np.nan,
                     "per_sample_median_reads": g["n_reads"].median(), "per_sample_min_reads": g["n_reads"].min(),
                     "per_sample_max_reads": g["n_reads"].max(),
                     "per_sample_median_per_million": g["per_million_reads"].median()})
    return pd.DataFrame(rows)


def combinations(reads, sample, method):
    """Reads in each mapping x BLAST state x rule, for the reads passing the filter and for the sampled filtered."""
    view = np.where(reads["passes_filter"], "pass", np.where(reads["sampled"], "filtered_sampled", "filtered"))
    g = reads.assign(view=view).groupby(["view", "map_state", "blast_state", "rule", "category"]).size()
    return [{"sample": sample, "method": method, "view": v, "map_state": m, "blast_state": b, "rule": r,
             "category": c, "n_reads": int(n)} for (v, m, b, r, c), n in g.items()]


def default_stratum(df):
    """The stratum of a filtered read when the table has no COLUMNS["blast_stratum"]: the cross of the quality band
    (<4, 4-7, 7-10, 10+) and the length band (<70, 70-140, 140+)."""
    q, length = num(df, "read_mean_q"), num(df, "read_length")
    qb = pd.cut(q, [-np.inf, 4, 7, 10, np.inf], right=False, labels=["q<4", "q4-7", "q7-10", "q10+"]).astype(str)
    lb = pd.cut(length, [-np.inf, 70, 140, np.inf], right=False, labels=["len<70", "len70-140", "len140+"]).astype(str)
    return qb + "_" + lb


def extrapolate(reads, sample, method):
    """The filtered reads of one sample and method. Those mapping to a non-human contig are strong non-human without
    BLAST, counted directly (stratum "non_human_contig"). The rest are stratified (COLUMNS["blast_stratum"], or
    default_stratum); in each stratum the categories of the sampled, assessed reads are scaled to the stratum size,
    with a Wilson interval. The total over strata (stratum "all") has two intervals: lo/hi, the sums of the strata's
    Wilson bounds (conservative, and never empty when a category was not seen in the sample), and lo_normal/hi_normal,
    the stratified normal approximation with the finite population correction."""
    filtered = reads[~reads["passes_filter"]]
    if filtered.empty:
        return []
    rows = []
    nonhuman = filtered["map_state"] == "non_human"
    if nonhuman.any():
        rows.append({"sample": sample, "method": method, "stratum": "non_human_contig", "stratum_size": int(nonhuman.sum()),
                     "n_sampled": 0, "n_assessed": 0, "category": "strong_non_human", "n_category": int(nonhuman.sum()),
                     "estimate": float(nonhuman.sum()), "lo": float(nonhuman.sum()), "hi": float(nonhuman.sum())})
    rest = filtered[~nonhuman]
    if COLUMNS["blast_stratum"] in rest.columns:
        stratum = rest[COLUMNS["blast_stratum"]].fillna("").astype(str)
        stratum = stratum.where(stratum != "", default_stratum(rest))
    else:
        stratum = default_stratum(rest)
    totals = {c: [0.0, 0.0, 0.0, 0.0, 0.0] for c in CATEGORIES[:-1]}  # estimate, variance, unestimated, lo, hi
    for name, g in rest.groupby(stratum):
        size = len(g)
        assessed = g[g["sampled"] & (g["category"] != "not_assessed")]
        n = len(assessed)
        for c in CATEGORIES[:-1]:
            k = int((assessed["category"] == c).sum())
            if n:
                p = k / n
                lo, hi = wilson(k, n)
                est, lo, hi = size * p, size * lo, size * hi
                fpc = (size - n) / (size - 1) if size > 1 else 0.0
                totals[c][0] += est
                totals[c][1] += size * size * p * (1 - p) / n * fpc
                totals[c][3] += lo
                totals[c][4] += hi
            else:
                est = lo = hi = np.nan
                totals[c][2] += size
            rows.append({"sample": sample, "method": method, "stratum": name, "stratum_size": size,
                         "n_sampled": int(g["sampled"].sum()), "n_assessed": n, "category": c, "n_category": k,
                         "estimate": est, "lo": lo, "hi": hi})
    for c, (est, var, unestimated, lo, hi) in totals.items():
        if c == "strong_non_human":
            est, lo, hi = (x + float(nonhuman.sum()) for x in (est, lo, hi))
        half = 1.96 * math.sqrt(var)
        rows.append({"sample": sample, "method": method, "stratum": "all", "stratum_size": len(filtered),
                     "n_sampled": int(rest["sampled"].sum()),
                     "n_assessed": int((rest["sampled"] & (rest["category"] != "not_assessed")).sum()),
                     "category": c, "n_category": np.nan, "estimate": est, "lo": lo, "hi": hi,
                     "lo_normal": max(est - half, 0.0), "hi_normal": est + half, "unestimated_reads": unestimated})
    return rows


# ---------------------------------------------------------------------------------------------------------------------
# Per-read disagreement table

def fates(calls):
    """read_id -> kept, removed, unclassified, filtered, from a calls table."""
    status = calls[COLUMNS["status"]].astype(str)
    classification = calls[COLUMNS["classification"]].fillna("").astype(str)
    fate = pd.Series("unclassified", index=calls.index)
    fate[(status == "C") & (classification == "microbial")] = "kept"
    fate[(status == "C") & (classification == "human")] = "removed"
    fate[status == "F"] = "filtered"
    ids = calls[COLUMNS["read_id"]].astype(str).str.replace(r"/[12]$", "", regex=True)
    by_read = pd.Series(fate.values, index=ids)
    return by_read[~by_read.index.duplicated()]


def load_truth(path, human_labels):
    t = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["read_id", "label"], dtype=str)
    t["read_id"] = t["read_id"].str.replace(r"/[12]$", "", regex=True)
    t = t.drop_duplicates("read_id")
    t["truth"] = np.where(t["label"].isin(human_labels), "human", "microbial")
    return t.set_index("read_id")


def disagrees(truth, fate):
    """A human read kept, or a microbial read not kept (removed as human, unclassified, filtered or missing)."""
    return ((truth == "human") & (fate == "kept")) | ((truth == "microbial") & (fate != "kept"))


def _fmt(v, spec="{:.0f}"):
    return "" if v is None or v != v or v == "" else spec.format(v)


def alignment_note(row, side):
    """'chr11:8650123 MAPQ 3, 210/480 bp (44%) aligned, 97% id, fails tier 2' for one side (human, nonhuman)."""
    ref = row.get(f"{side}_aln_ref", "")
    if not isinstance(ref, str) or ref == "":
        return ""
    length, seq_length = row.get(f"{side}_aln_length"), row.get("seq_length")
    prop, identity = row.get(f"{side}_aln_prop"), row.get(f"{side}_aln_identity")
    parts = [f"{ref}:{_fmt(row.get(f'{side}_aln_pos'))}", f"MAPQ {_fmt(row.get(f'{side}_aln_mapq'))}"]
    aligned = f"{_fmt(length)}/{_fmt(seq_length)} bp" if length == length and length is not None else ""
    if prop == prop and prop is not None:
        aligned += f" ({prop:.0%})"
    note = " ".join(parts) + (f", {aligned.strip()} aligned" if aligned.strip() else "")
    if identity == identity and identity is not None:
        note += f", {identity:.0%} id"
    if side == "human":
        passes = row.get("human_aln_tier2")
        if passes is not None and passes == passes:
            note += ", passes tier 2" if bool(passes) else ", fails tier 2"
    if row.get("primary_aln") == ("human" if side == "human" else "non_human"):
        note += " [primary]"
    return note


def hit_note(row, side):
    """'Escherichia coli 900 bits, 99% id, 95% cov' for the best hit of one side (human, nonhuman)."""
    bits = row.get(f"{side}_bitscore")
    if bits is None or bits != bits:
        return ""
    if side == "nonhuman":
        name = next((v for v in (row.get("nonhuman_name"), row.get("nonhuman_taxid")) if isinstance(v, str) and v), "")
        subject = row.get("nonhuman_subject")
    else:
        name = ""
        subject = row.get("human_subject")
        subject = subject.split(";")[0] if isinstance(subject, str) else subject
    note = f"{name} {bits:.0f} bits, {_fmt(row.get(f'{side}_pident'))}% id, {_fmt(row.get(f'{side}_qcov'))}% cov"
    if isinstance(subject, str) and subject:
        note += f" ({subject})"
    return note.strip()


def notes(row):
    human, nonhuman = alignment_note(row, "human"), alignment_note(row, "nonhuman")
    if human or nonhuman:
        mm = "; ".join(x for x in (f"human {human}" if human else "no human alignment",
                                   f"non-human {nonhuman}" if nonhuman else "no non-human alignment"))
    elif row.get("map_state") in (None, "unmapped") or row.get("map_state") != row.get("map_state"):
        mm = "unmapped"
    else:
        mm = f"{row.get('map_state')} (no alignment details in the table)"
    if row.get("blast_state") == "B0":
        bl = "not searched" if row.get("not_assessed_reason") != "blast_failed" else "search failed"
    else:
        h, n = hit_note(row, "human"), hit_note(row, "nonhuman")
        bl = "; ".join([f"best human hit {h}" if h else "no human hit",
                        f"best non-human hit {n}" if n else "no non-human hit"])
    return f"minimap2: {mm} | BLAST: {bl} | {row.get('rule', '')}"


def alignment_columns(df):
    """The best human and non-human alignment columns. Tables without them (before the paper-blast-scope branch) have
    only the primary alignment, which is put on the human or the non-human side by its contig."""
    out = pd.DataFrame(index=df.index)
    have = COLUMNS["human_aln_ref"] in df.columns or COLUMNS["nonhuman_aln_ref"] in df.columns
    names = ["ref", "pos", "mapq", "length", "prop", "identity"]
    if have:
        for side in ("human", "nonhuman"):
            for name in names:
                col = COLUMNS[f"{side}_aln_{name}"]
                out[f"{side}_aln_{name}"] = df[col] if col in df.columns else np.nan
        out["human_aln_tier2"] = df[COLUMNS["human_aln_tier2"]] if COLUMNS["human_aln_tier2"] in df.columns else np.nan
        out["primary_aln"] = text(df, "primary_aln")
        return out
    ref_name = text(df, "ref_name")
    mapped = ~flag(df, "unmapped") & (text(df, "ref") != "")
    is_nonhuman = ref_name.isin(NON_HUMAN_REF_NAMES)
    length = num(df, "query_end") - num(df, "query_start")
    shown_ref = np.where(ref_name.isin(["", "non-human"]), text(df, "ref"), ref_name)
    primary = {"ref": pd.Series(shown_ref, index=df.index), "pos": num(df, "pos"), "mapq": num(df, "mapq"),
               "length": length, "prop": num(df, "total_aligned_prop"), "identity": num(df, "identity")}
    for side, mask in (("human", mapped & ~is_nonhuman), ("nonhuman", mapped & is_nonhuman)):
        for name in names:
            out[f"{side}_aln_{name}"] = primary[name].where(mask, np.nan if name != "ref" else "")
    out["human_aln_tier2"] = (df["map_state"] == "human_good").where(mapped & ~is_nonhuman, np.nan)
    out["primary_aln"] = np.where(mapped, np.where(is_nonhuman, "non_human", "human"), "")
    return out


READ_COLUMNS = ["map_state", "blast_state", "category", "rule", "not_assessed_reason", "passes_filter", "sampled"]
BLAST_OUT = ["human_bitscore", "human_qcov", "human_pident", "human_subject", "nonhuman_bitscore", "nonhuman_qcov",
             "nonhuman_pident", "nonhuman_taxid", "nonhuman_name", "nonhuman_subject"]
PROFILE = ["read_length", "read_mean_q", "read_compression"]


def read_level(tables):
    """One row per read from the per-method tables (with assign_categories): the mapping, BLAST and category of a read
    describe the read, not the method, so the row of the first method with an assessed category is taken.
    category_conflict marks reads whose category differs between methods (e.g. BLAST skipped for one method)."""
    frames = []
    for order, (method, df) in enumerate(tables.items()):
        if df is None or df.empty:
            continue
        f = pd.DataFrame({"read_id": df[COLUMNS["read_id"]].values}, index=df.index)
        for c in READ_COLUMNS:
            f[c] = df[c]
        for c in BLAST_OUT + PROFILE + ["seq_length"]:
            col = COLUMNS[c]
            f[c] = df[col] if col in df.columns else np.nan
        f = f.join(alignment_columns(df))
        f["_order"] = order + 10 * (df["category"] == "not_assessed").astype(int)
        frames.append(f)
    if not frames:
        return pd.DataFrame(columns=["read_id"] + READ_COLUMNS)
    allrows = pd.concat(frames, ignore_index=True)
    conflict = allrows[allrows["category"] != "not_assessed"].groupby("read_id")["category"].nunique() > 1
    best = allrows.sort_values("_order", kind="stable").drop_duplicates("read_id").drop(columns="_order")
    best["category_conflict"] = best["read_id"].map(conflict).eq(True)
    return best.set_index("read_id")


def disagreement_table(sample, calls_by_method, reads, truth, truth_curated=None):
    """One row per read on which at least one method disagrees with the truth."""
    fate = pd.DataFrame({m: fates(c) for m, c in calls_by_method.items() if c is not None})
    # the reads of this sample are those in at least one method's calls; a read absent from one method is missing
    fate = fate.fillna("missing")
    t = truth.reindex(fate.index)
    keep = t["truth"].notna()
    fate, t = fate[keep], t[keep]
    any_dis = pd.Series(False, index=fate.index)
    for m in fate.columns:
        any_dis |= disagrees(t["truth"], fate[m])
    ids = fate.index[any_dis]
    out = pd.DataFrame({"read_id": ids, "sample": sample, "truth": t.loc[ids, "truth"].values,
                        "truth_label": t.loc[ids, "label"].values})
    if truth_curated is not None:
        cur = truth_curated.reindex(ids)
        out["truth_curated"] = cur["truth"].values
        out["truth_curated_label"] = cur["label"].values
    for m in fate.columns:
        out[f"call_{m}"] = fate.loc[ids, m].values
        out[f"disagrees_{m}"] = disagrees(t.loc[ids, "truth"], fate.loc[ids, m]).values
    info = reads.reindex(ids)
    info.index = out.index
    out = pd.concat([out, info], axis=1)
    out["category"] = out["category"].fillna("not_assessed")
    out["not_assessed_reason"] = out["not_assessed_reason"].where(out["map_state"].notna(), "no_per_read_record")
    out["notes"] = [notes(r) if r["map_state"] == r["map_state"] else "no mapping or BLAST record for this read"
                    for r in out.to_dict("records")]
    return out


# ---------------------------------------------------------------------------------------------------------------------
# Leak overlap across methods

def leaked_reads(sample, tables):
    """Every read kept, passing the filter and in a leak category (strong human, weak human, cannot exclude) by at
    least one method, with one boolean column per method that leaked it."""
    methods = [m for m, df in tables.items() if df is not None]
    reads = read_level(tables)
    leaked = {}
    for m in methods:
        df = tables[m]
        mask = df["passes_filter"] & df["category"].isin(LEAK_CATEGORIES)
        leaked[m] = set(df.loc[mask, COLUMNS["read_id"]])
    ids = sorted(set().union(*leaked.values())) if leaked else []
    out = pd.DataFrame({"read_id": ids})
    out["sample"] = sample
    for m in methods:
        out[m] = out["read_id"].isin(leaked[m])
    out["n_methods"] = out[methods].sum(axis=1) if methods else 0
    out["methods"] = out[methods].apply(lambda r: "+".join(m for m in methods if r[m]), axis=1) if len(out) else ""
    info = reads.reindex(ids)[["category"] + PROFILE].reset_index(drop=True)
    out = pd.concat([out, info], axis=1)
    return out


def upset_counts(leaked, methods):
    rows = []
    for sample, s in [(x, g) for x, g in leaked.groupby("sample")] + [("all", leaked)]:
        for category, c in [("leaked", s)] + [(x, g) for x, g in s.groupby("category")]:
            for combo, g in c.groupby(methods):
                combo = combo if isinstance(combo, tuple) else (combo,)
                row = {"sample": sample, "category": category}
                row.update(dict(zip(methods, combo)))
                row["methods"] = "+".join(m for m, on in zip(methods, combo) if on)
                row["n_methods"] = sum(combo)
                row["n_reads"] = len(g)
                rows.append(row)
    return pd.DataFrame(rows)


def overlap_profiles(leaked, methods):
    rows = []
    groups = [("all_methods", leaked["n_methods"] == len(methods))] + \
        [(f"only_{m}", leaked[m] & (leaked["n_methods"] == 1)) for m in methods]
    for sample, s in [(x, g) for x, g in leaked.groupby("sample")] + [("all", leaked)]:
        for category, c in [("leaked", s)] + [(x, g) for x, g in s.groupby("category")]:
            for name, mask in groups:
                g = c[mask.reindex(c.index)]
                row = {"sample": sample, "category": category, "group": name, "n_reads": len(g)}
                for p in PROFILE:
                    v = pd.to_numeric(g[p], errors="coerce")
                    row[f"median_{p}"] = v.median()
                    row[f"q25_{p}"] = v.quantile(0.25)
                    row[f"q75_{p}"] = v.quantile(0.75)
                rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------------------

def discover_samples(outdir):
    return sorted(d for d in os.listdir(outdir) if os.path.isdir(os.path.join(outdir, d))
                  and not d.startswith(("pipeline_info", ".")))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="out", help="pipeline output directory")
    ap.add_argument("--samples", nargs="+", help="samples (default: every folder of --outdir)")
    ap.add_argument("--methods", nargs="+", default=METHODS)
    ap.add_argument("--results", default="results/five_categories")
    ap.add_argument("--min_blast_cov", type=float, default=80, help="as the pipeline's --blast_min_cov")
    ap.add_argument("--min_blast_pident", type=float, default=90, help="as the pipeline's --blast_min_pident")
    ap.add_argument("--bitscore_ratio", type=float, default=1.1,
                    help="R, as the pipeline's --blast_bitscore_ratio: the strong-human test only")
    ap.add_argument("--min_mapq", type=int, default=10, help="tier 2 MAPQ (used only without a map_state column)")
    ap.add_argument("--min_aligned_prop", type=float, default=0.5,
                    help="tier 2 aligned proportion (used only without a map_state column)")
    ap.add_argument("--min_qual", type=float, default=7, help="the filter (used only without a passes_filter column)")
    ap.add_argument("--min_length", type=int, default=140,
                    help="the filter (used only without a passes_filter column)")
    ap.add_argument("--per_read_kinds", nargs="+", default=["leaks"],
                    help="the per-read tables with mapping and BLAST, first found used (e.g. leaks full)")
    truth = ap.add_mutually_exclusive_group()
    truth.add_argument("--truth_tsv", help="read_id<TAB>label (e.g. read2truth.ont.tsv), for the disagreement table")
    truth.add_argument("--truth_all_human", action="store_true",
                       help="every read is human (HPRC), for the disagreement table")
    ap.add_argument("--truth_curated_tsv", help="read_id<TAB>label, curated labels (e.g. read2truth.ont.curated.tsv)")
    ap.add_argument("--human_labels", nargs="+", default=["human"])
    args = ap.parse_args()
    if args.bitscore_ratio < 1:
        ap.error("--bitscore_ratio must be at least 1")
    _CUTOFFS.update(min_qual=args.min_qual, min_length=args.min_length)
    samples = args.samples or discover_samples(args.outdir)
    os.makedirs(args.results, exist_ok=True)
    params = dict(min_cov=args.min_blast_cov, min_pident=args.min_blast_pident, ratio=args.bitscore_ratio,
                  min_mapq=args.min_mapq, min_aligned_prop=args.min_aligned_prop, min_qual=args.min_qual,
                  min_length=args.min_length)
    truth_tab = load_truth(args.truth_tsv, set(args.human_labels)) if args.truth_tsv else None
    curated = load_truth(args.truth_curated_tsv, set(args.human_labels)) if args.truth_curated_tsv else None

    per_sample, combos, extrap, leaked_all = [], [], [], []
    for sample in samples:
        tables, calls_by_method = {}, {}
        for method in args.methods:
            calls = load_method(args.outdir, sample, method, ("calls",))
            df = load_method(args.outdir, sample, method, args.per_read_kinds)
            calls_by_method[method] = calls
            if df is None:
                print(f"skip {sample} {method}: no {'/'.join(args.per_read_kinds)} table")
                continue
            df = assign_categories(df, **params)
            tables[method] = df
            reads = df[kept(df)]
            per_sample += count_categories(reads, sample, method, load_denominators(args.outdir, sample, method, calls))
            combos += combinations(reads, sample, method)
            extrap += extrapolate(reads, sample, method)
        if not tables:
            continue
        kept_tables = {m: df[kept(df)] for m, df in tables.items()}
        leaked = leaked_reads(sample, kept_tables)
        if len(leaked):
            leaked_all.append(leaked)
        if truth_tab is not None or args.truth_all_human:
            if args.truth_all_human:
                ids = pd.Index(sorted(set().union(*(fates(c).index for c in calls_by_method.values() if c is not None))))
                sample_truth = pd.DataFrame({"label": "human", "truth": "human"}, index=ids)
            else:
                sample_truth = truth_tab
            dis = disagreement_table(sample, calls_by_method, read_level(tables), sample_truth, curated)
            os.makedirs(os.path.join(args.results, "disagreements"), exist_ok=True)
            path = os.path.join(args.results, "disagreements", f"{sample}_disagreements.tsv.gz")
            dis.to_csv(path, sep="\t", index=False)
            print(f"{sample}: {len(dis)} reads where a method disagrees with the truth -> {path}")

    if not per_sample:
        raise SystemExit("no per-read tables found")
    per_sample = pd.DataFrame(per_sample)
    per_sample.to_csv(os.path.join(args.results, "categories_per_sample.tsv"), sep="\t", index=False)
    pool(per_sample).to_csv(os.path.join(args.results, "categories_pooled.tsv"), sep="\t", index=False)
    pd.DataFrame(combos).to_csv(os.path.join(args.results, "combinations.tsv"), sep="\t", index=False)
    pd.DataFrame(extrap).to_csv(os.path.join(args.results, "filtered_extrapolation.tsv"), sep="\t", index=False)
    if leaked_all:
        methods = [m for m in args.methods if any(m in t.columns for t in leaked_all)]
        leaked = pd.concat(leaked_all, ignore_index=True)
        for m in methods:
            leaked[m] = leaked[m].eq(True)
        leaked.to_csv(os.path.join(args.results, "leak_overlap_reads.tsv.gz"), sep="\t", index=False)
        upset_counts(leaked, methods).to_csv(os.path.join(args.results, "leak_overlap_upset.tsv"), sep="\t", index=False)
        overlap_profiles(leaked, methods).to_csv(os.path.join(args.results, "leak_overlap_profiles.tsv"), sep="\t",
                                                 index=False)
    show = per_sample.pivot_table(index=["sample", "method"], columns="category", values="n_reads", sort=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(show.to_string())
    print(f"wrote {args.results}")


if __name__ == "__main__":
    main()
