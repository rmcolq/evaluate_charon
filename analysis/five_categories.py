#!/usr/bin/env python3
"""Put every read a method kept into one of five categories, from its minimap2 mapping and its BLAST search.

The categories, from most to least human (the rules are the "Binning rule: five categories" table of the paper plan):

  strong_human      a BLAST human hit passing coverage and identity, with a human bitscore at least R times the best
                    non-human one (or no non-human hit): the pipeline's blast_human_pass and blast_human_specific
                    (tier 3 and 4's BLAST tests), in a read with a good human alignment (leak tier 4) or with no
                    usable human alignment (tier 1a = 2)
  weak_human        a good human alignment with no confirming BLAST hit (no hit, a hit below the thresholds, or the
                    ratio test failed); or no usable human alignment and a human hit at least as strong as any
                    non-human hit that fails a strong-human test
  cannot_exclude    no usable human alignment and no BLAST hit, or only a human hit below the thresholds; or a good
                    human alignment whose best non-human BLAST hit is higher than the human one (or the only hit)
  weak_non_human    no usable human alignment, and a non-human hit with a higher bitscore than the human hit
  strong_non_human  maps to a non-human contig of the reference (EBV, fungi, Mycoplasma; not BLASTed), or no usable
                    human alignment and only non-human BLAST hits
  not_assessed      no BLAST result (not searched, or the search failed), a read that was not mapped (empty
                    map_state), or a read failing --min_eval_qual or --min_eval_length which is not in the random
                    BLAST sample of filtered reads

"No usable human alignment" means unmapped, or a human alignment failing tier 2 (--min_mapq, --min_aligned_prop):
such a read is treated as unmapped. A read with both a human and a non-human alignment (map_state "both") is binned
by its human alignment, as a good or a weak one (human_aln_good; a human secondary has MAPQ 0, so it is weak); those
reads are counted separately in the combinations table. A bitscore tie goes to the human side (HUMAN_WINS_TIES, decided
by the user 2026-12-09).

Inputs are the per-read tables the pipeline writes, <outdir>/<sample>/<sample>_<method>_<kind>.parquet or .csv.gz
(tables.py): "leaks" (every read a method kept, with its mapping and BLAST columns) and "calls" (every read, with its
call, length, quality and complexity); and, when they exist, <sample>_<method>_strata.csv (the stratum populations of
the BLAST sample of filtered reads) and <sample>_truth_check (the reads with non-human truth a method did not keep,
mapped and BLASTed like the kept reads). The column names are all in COLUMNS below; runs before the paper-blast-scope
branch lack some, which are then derived from older columns (five_categories.md).

Outputs, in --results:

  categories_per_sample.tsv   per sample, method and category: reads, reads per million input reads, bases (whole
                              read lengths) and bases per Gb of input; human_aligned_bases (_per_gb), the read bases
                              aligned to human contigs, the paper's headline; blast_human_aligned_bases (_per_gb),
                              BLAST-only human bases of reads with no human alignment, kept apart; n_guard_escape.
                              Reads passing the filter only; the filtered reads are one more row,
                              not_assessed_filtered. Also the two headline sums, possible_human (strong + weak +
                              cannot exclude) and confirmed_human (strong).
  categories_pooled.tsv       the same per method over all samples (group "all") and per sample group
                              (--sample_groups or --first_group_size: the first 10 HPRC samples, on which the guard
                              was tuned, and the later 20), with 95% Wilson intervals on the rates per million and
                              the per-sample median and range
  categories_by_band.tsv      per sample, method, quality band (--quality_bands) and length band (--length_bands),
                              two separate stratifications, and category: the kept reads, passing the filter or not
  categories_by_band_pooled.tsv  the same summed per group, with Wilson intervals (Fig. 4a)
  aligned_bases_per_sample.tsv  per sample, method, view (pass / all kept reads) and read set (each category, then
                              leak tiers tier1-tier4 and tier1a, nested as the summary's): the distribution of
                              human_aligned_frac and human_aligned_bases (median, 5th and 95th percentiles, reads
                              above 0.9 and below 0.1) and the BLAST-only bases
  aligned_bases_pooled.tsv    the same over all samples (group "all") and per sample group, from the reads
  guard_escape_per_sample.tsv per sample, method (Charon only), view and category: released reads escaping Charon's
                              low-complexity guard (compression below its threshold, microbial-unique share not),
                              in all (annot_class "all") and per annotation class of their human alignment
  guard_escape_pooled.tsv     the same over all samples and per sample group
  combinations.tsv            per sample and method, the reads in each map_state x BLAST state x rule, with the
                              category, so that any combination the rules do not expect shows as a count
  filtered_extrapolation.tsv  the reads failing the filter, per stratum: the BLAST sample's categories scaled to the
                              stratum's population (from the strata table), with 95% intervals; then summed per
                              sample and method (stratum "all")
  disagreements/<sample>_disagreements.tsv.gz
                              with --truth_tsv or --truth_all_human: one row per read on which at least one method
                              disagrees with the truth (a human read kept, a microbial read not kept); the mapping
                              and BLAST of reads no method kept come from the truth check
  leak_overlap_upset.tsv      per sample (and pooled, sample "all") and category, the number of leaked reads (kept,
                              passing the filter, in strong human, weak human or cannot exclude) for each set of
                              methods that kept them: one boolean column per method, ready for an UpSet plot
  leak_overlap_profiles.tsv   length, quality, complexity and GC of the reads leaked by every method and of those leaked
                              by one method only, per sample, pooled, and per category
  leak_overlap_reads.tsv.gz   every leaked read, with the methods that leaked it and its profile
  category_reads.tsv.gz       every kept read, per sample and method: category, passes_filter, read_length,
                              read_mean_q, read_compression, read_gc and Charon's compression (for GC against
                              complexity per category)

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

from bands_groups import LENGTH_EDGES, QUALITY_EDGES, add_bands, add_group_args, band_order, group_views, \
    load_groups
from tables import read_table, table_path

# ---------------------------------------------------------------------------------------------------------------------
# Column names of the per-read tables (*_leaks, <sample>_truth_check), as the pipeline writes them since the
# paper-blast-scope branch (its PR text, "Per-read columns"; docs/details.md). The left side is the name used in this
# script, the right side the column. FALLBACKS gives older columns used when a table (a run before that branch) lacks
# one; the columns with no fallback are derived (see derive_map_state, human_alignment_good, blast_tests).
COLUMNS = {
    "read_id": "read_id",
    "classification": "classification",        # microbial = kept
    "status": "status",                        # C, U, F
    "map_state": "map_state",                  # human_good, human_weak, non_human, unmapped, both; "" = not mapped
    "passes_filter": "passes_filter",          # own mean quality >= --min_eval_qual and length >= --min_eval_length
    "filter_stratum": "filter_stratum",        # stratum of a read failing the filter, e.g. q4-7_len140+
    "blast_searched": "blast_searched",        # the search of this read finished
    "blast_failed": "blast_failed",            # the search of this read failed
    "blast_nonhuman_run": "blast_nonhuman_run",  # the read was compared with non-human sequence (--blast_nonhuman)
    "blast_sampled": "blast_sampled",          # searched as part of the stratified sample of the filtered reads
    "blast_stratum": "blast_stratum",          # its stratum
    "blast_any_hit": "blast_any_hit",          # searched, with any hit
    "blast_human_pass": "blast_human_pass",    # human hit passes --blast_min_cov/--blast_min_pident (tier 3's test)
    "blast_human_specific": "blast_human_specific",  # that and human >= R x best non-human (tier 4's test)
    "human_bitscore": "human_bitscore",
    "human_qcov": "human_qcov",
    "human_pident": "human_pident",
    "human_hit": "human_hit",                  # best human hit, acc:start-end
    "nonhuman_bitscore": "nonhuman_bitscore",
    "nonhuman_qcov": "nonhuman_qcov",
    "nonhuman_pident": "nonhuman_pident",
    "nonhuman_taxid": "nonhuman_taxid",
    "nonhuman_name": "nonhuman_name",          # needs the BLAST taxdb
    "nonhuman_acc": "nonhuman_acc",            # best non-human hit's accession
    "read_length": "read_length",
    "read_mean_q": "read_mean_q",
    "read_compression": "read_compression",     # gzip ratio of the kept read (read_complexity.py), Charon's measure
    "read_gc": "read_gc",                      # GC fraction of the kept read, (G+C)/(A+C+G+T), N ignored (read-gc branch)
    "truth": "truth",                          # truth check only: the truth label
    "not_kept_by": "not_kept_by",              # truth check only: methods that did not keep the read
    # minimap2: the primary alignment (older columns, the fallback)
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
    "human_aln_good": "human_aln_good",        # the best human alignment passes tier 2 (empty without one)
    "leak_tier1a": "leak_tier1a",
    # human bases of the read (paper-aligned-bases branch): minimap2's primary and supplementary pieces on human
    # contigs, overlaps once (0 for a mapped read with none; empty if not mapped), and apart from it, for a read
    # with no human alignment, a passing human BLAST hit's coverage x read length
    "human_aligned_bases": "human_aligned_bases",
    "human_aligned_frac": "human_aligned_frac",
    "blast_human_aligned_bases": "blast_human_aligned_bases",
    # Charon's low-complexity guard (paper-aligned-bases branch): a released read with compression below the guard's
    # threshold and a microbial-unique share not below it. Derived from compression and microbial_unique_prop (the
    # Charon report's columns) with --guard_compression / --guard_unique_prop where the table has no guard_escape
    "guard_escape": "guard_escape",
    "compression": "compression",              # Charon's compression (not read_compression, the gzip ratio)
    "microbial_unique_prop": "microbial_unique_prop",
    "annot_class": "annot_class",              # T2T annotation class of the best human alignment (--annotation)
}
ALN_FIELDS = ["ref", "ref_name", "pos", "mapq", "length", "prop", "identity", "type"]   # type: primary/supplementary/secondary
for _side in ("human", "nonhuman"):
    for _field in ALN_FIELDS:
        COLUMNS[f"{_side}_aln_{_field}"] = f"{_side}_aln_{_field}"
FALLBACKS = {"human_hit": ["human_accs"]}     # human_accs (all human hits) on runs before paper-blast-scope
# ---------------------------------------------------------------------------------------------------------------------

CATEGORIES = ["strong_human", "weak_human", "cannot_exclude", "weak_non_human", "strong_non_human", "not_assessed"]
LEAK_CATEGORIES = ["strong_human", "weak_human", "cannot_exclude"]
MAP_STATES = ["human_good", "human_weak", "non_human", "unmapped", "both"]
METHODS = ["charon", "deacon", "deacon_sensitive", "nohuman"]
# A bitscore tie between the best human and the best non-human hit counts for the human side: an unmapped read is weak
# human, and a read with a good human alignment is not "non-human higher". (Equal bitscores mean the same sequence is
# in both databases, e.g. human contamination in a microbial assembly.) Decided by the user 2026-12-09.
HUMAN_WINS_TIES = True
NON_HUMAN_REF_NAMES = {"EBV", "non-human"}
# Charon's guard defaults for single-end reads (charon dehost v1.2.0; bin/read_scores.py), used only for tables without
# a guard_escape column
_GUARD = {"compression": 0.25, "unique_prop": 0.3}
FRAC_HIGH, FRAC_LOW = 0.9, 0.1    # human_aligned_frac counted above FRAC_HIGH and below FRAC_LOW


def wilson(k, n, z=1.96):
    """95% Wilson interval for k successes in n trials."""
    if n is None or n == 0 or k != k:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(max(p * (1 - p) / n + z * z / (4 * n * n), 0.0))
    return max(0.0, (c - h) / d), min(1.0, (c + h) / d)


def column(df, name):
    """The table's column for a name of COLUMNS (or its FALLBACKS), or None if it has none."""
    for col in [COLUMNS[name]] + FALLBACKS.get(name, []):
        if col in df.columns:
            return col
    return None


def has(df, name):
    return column(df, name) is not None


def flag(df, name, default=False):
    """A True/False column (missing values False), or default where the table does not have it."""
    col = column(df, name)
    if col is None:
        return pd.Series(default, index=df.index)
    values = df[col]
    if values.dtype == bool:
        return values
    if values.dtype == object:
        return values.map(lambda v: str(v).strip().lower() in ("true", "1", "1.0", "yes") if v == v else False) \
            .astype(bool)
    return pd.to_numeric(values, errors="coerce").fillna(0).astype(bool)


def num(df, name):
    col = column(df, name)
    if col is None:
        return pd.Series(np.nan, index=df.index)
    return pd.to_numeric(df[col], errors="coerce")


def text(df, name):
    col = column(df, name)
    if col is None:
        return pd.Series("", index=df.index)
    return df[col].fillna("").astype(str)


# ---------------------------------------------------------------------------------------------------------------------
# Read state

def derive_map_state(df, min_mapq, min_aligned_prop):
    """The read's mapping state: COLUMNS["map_state"], where an empty value (a read that was not mapped) becomes
    "not_mapped". Tables without it (runs before paper-blast-scope): from the primary alignment, a non-human contig is
    non_human, a human contig passing tier 2 (MAPQ and aligned proportion) human_good, any other human alignment
    human_weak, no alignment unmapped; "both" cannot be told from the primary alignment alone."""
    if has(df, "map_state"):
        state = text(df, "map_state")
        return state.where(state != "", "not_mapped")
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
    """Whether the read's best human alignment passes tier 2. For human_good/human_weak this is the state; for "both"
    it is COLUMNS["human_aln_good"] (False for a human secondary, which has MAPQ 0, so such a read is binned as
    unmapped), else the human alignment's MAPQ and aligned proportion, else leak tier >= 2."""
    good = map_state == "human_good"
    both = map_state == "both"
    if both.any():
        if has(df, "human_aln_good"):
            both_good = flag(df, "human_aln_good")
        elif has(df, "human_aln_mapq"):
            both_good = (num(df, "human_aln_mapq") >= min_mapq) & (num(df, "human_aln_prop") >= min_aligned_prop)
        else:
            both_good = num(df, "leak_tier").fillna(0) >= 2
        good = good | (both & both_good)
    return good


def blast_tests(df, min_cov, min_pident, ratio):
    """(pass, specific): a human hit passing coverage and identity (tier 3's BLAST test), and that plus the read
    compared with non-human sequence and human bitscore >= R x the best non-human, or no non-human hit (tier 4's).
    Taken from the pipeline's blast_human_pass and blast_human_specific when the table has them, so the categories use
    the run's own thresholds (--min_blast_cov etc. are then unused); else computed here the same way."""
    h, n = num(df, "human_bitscore"), num(df, "nonhuman_bitscore")
    own_pass = h.notna() & (num(df, "human_qcov") >= min_cov) & (num(df, "human_pident") >= min_pident)
    own_specific = own_pass & flag(df, "blast_nonhuman_run", default=True) & (n.isna() | (h >= ratio * n))
    passed = flag(df, "blast_human_pass") if has(df, "blast_human_pass") else own_pass
    specific = flag(df, "blast_human_specific") if has(df, "blast_human_specific") else own_specific
    return passed, specific, own_pass, own_specific


def blast_state(df, min_cov, min_pident, ratio):
    """The BLAST state of each read, as in the plan's table:
    B0 not searched or failed; B1 searched, no hit; B2 human hit only, passing coverage and identity; B3 human hit only,
    below them; B4 both, human at least R times the non-human bitscore; B5 both, within a factor R; B6 both, non-human at
    least R times the human; B7 non-human hits only."""
    searched = flag(df, "blast_searched") & ~flag(df, "blast_failed")
    h, n = num(df, "human_bitscore"), num(df, "nonhuman_bitscore")
    has_h, has_n = h.notna(), n.notna()
    good = blast_tests(df, min_cov, min_pident, ratio)[0]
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
    """Add map_state, blast_state, passes_filter, sampled, stratum, category, rule and not_assessed_reason to a
    per-read table.

    rule names the row of the plan's table that decided the read: M1 (good human alignment), M3 (non-human contig) or
    M4 (unmapped, or a weak human alignment treated as unmapped), then the BLAST case."""
    out = df.copy()
    map_state = derive_map_state(df, min_mapq, min_aligned_prop)
    bstate = blast_state(df, min_cov, min_pident, ratio)
    h, n = num(df, "human_bitscore"), num(df, "nonhuman_bitscore")
    has_h, has_n = h.notna(), n.notna()
    searched = bstate != "B0"
    good_hit, specific, own_pass, own_specific = blast_tests(df, min_cov, min_pident, ratio)
    strong = searched & has_h & good_hit & specific
    human_ge = (h >= n) if HUMAN_WINS_TIES else (h > n)    # with both hits
    nonhuman_higher = has_n & (~has_h | ~human_ge)

    not_mapped = map_state == "not_mapped"
    m1 = human_alignment_good(df, map_state, min_mapq, min_aligned_prop) & (map_state != "non_human")
    m3 = map_state == "non_human"
    m4 = ~m1 & ~m3 & ~not_mapped     # unmapped, weak human alignment, or "both" with a weak human alignment

    category = pd.Series("", index=df.index, dtype=object)
    rule = pd.Series("", index=df.index, dtype=object)

    def put(mask, cat, name):
        todo = mask & (category == "")
        category[todo] = cat
        rule[todo] = name

    put(not_mapped, "not_assessed", "not_mapped")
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
    if has(df, "passes_filter"):
        passes = flag(df, "passes_filter")
    elif has(df, "read_mean_q") and has(df, "read_length"):
        passes = (num(df, "read_mean_q") >= min_qual) & (num(df, "read_length") >= min_length)
    else:
        passes = pd.Series(True, index=df.index)
    sampled = flag(df, "blast_sampled") & ~passes
    reason = pd.Series("", index=df.index, dtype=object)
    na = category == "not_assessed"
    reason[na] = np.where(flag(df, "blast_failed")[na], "blast_failed", "not_searched")
    reason[not_mapped] = "not_mapped"
    filtered_out = ~passes & ~sampled & ~m3
    # a filtered read keeps its own category in category_if_searched (e.g. a non-human mapping), for inspection
    out["category_if_searched"] = category.copy()
    category[filtered_out] = "not_assessed"
    reason[filtered_out] = "filtered"

    out["map_state"] = map_state
    out["blast_state"] = bstate
    out["passes_filter"] = passes
    out["sampled"] = sampled
    out["stratum"] = read_stratum(df, passes, min_qual, min_length)
    out["category"] = category
    out["rule"] = rule
    out["not_assessed_reason"] = reason
    # where the pipeline's BLAST tests are given, whether thresholds given here would decide them differently
    out["blast_tests_differ"] = ((own_pass != good_hit) | (own_specific != specific)) & searched & has_h
    return out


def _band(value, edges, prefix):
    """As bin/blast_scope.py: <prefix><lo>-<hi>, or <prefix><last>+; a missing value is 0."""
    value = 0 if value != value else value
    lo = 0
    for edge in edges:
        if value < edge:
            return f"{prefix}{lo:g}-{edge:g}"
        lo = edge
    return f"{prefix}{lo:g}+"


def default_stratum(df, min_qual=7, min_length=140):
    """The stratum of a filtered read when the table has no filter_stratum or blast_stratum, named as the pipeline's
    bin/blast_scope.py does: quality bands q0-4, q4-<Q>, q<Q>+ crossed with length bands len0-70, len70-<L>, len<L>+."""
    q_edges = [e for e in sorted({4, min_qual}) if 0 < e <= min_qual]
    l_edges = [e for e in sorted({70, min_length}) if 0 < e <= min_length]
    q, length = num(df, "read_mean_q"), num(df, "read_length")
    return pd.Series([_band(a, q_edges, "q") + "_" + _band(b, l_edges, "len") for a, b in zip(q, length)],
                     index=df.index, dtype=object)


def read_stratum(df, passes, min_qual, min_length):
    """The stratum of each read failing the filter: filter_stratum (set for every filtered read), else blast_stratum
    (sampled reads), else default_stratum. Empty for passing reads."""
    stratum = pd.Series("", index=df.index, dtype=object)
    for name in ("filter_stratum", "blast_stratum"):
        values = text(df, name).replace({"None": "", "nan": ""})
        stratum = stratum.where(stratum != "", values)
    stratum = stratum.where(stratum != "", default_stratum(df, min_qual, min_length))
    return stratum.where(~passes, "")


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


def load_truth_check(outdir, sample):
    """The pipeline's truth check of a sample, <outdir>/<sample>/<sample>_truth_check.parquet or .csv.gz: the reads
    with non-human truth that a method did not keep, mapped and BLASTed like the kept reads (samplesheet column truth).
    None if the sample has none."""
    base = os.path.join(outdir, sample, f"{sample}_truth_check")
    for ext in (".parquet", ".csv.gz", ".csv"):
        if os.path.exists(base + ext):
            df = read_table(base + ext)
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
    aligned, blast_bases = num(passing, "human_aligned_bases"), num(passing, "blast_human_aligned_bases")
    escape = guard_escape(passing)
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
            a, bb = _total(num(filtered, "human_aligned_bases")), _total(num(filtered, "blast_human_aligned_bases"))
            e = guard_escape(filtered)
        else:
            k, b = int(mask.sum()), float(length[mask].sum())
            a, bb, e = _total(aligned[mask]), _total(blast_bases[mask]), escape[mask]
        rows.append({"sample": sample, "method": method, "category": name, "n_reads": k,
                     "per_million_reads": k / n_reads * 1e6 if n_reads else np.nan,
                     "bases": b, "bases_per_gb": b / bases * 1e9 if bases else np.nan,
                     "human_aligned_bases": a, "human_aligned_bases_per_gb": a / bases * 1e9 if bases else np.nan,
                     "blast_human_aligned_bases": bb,
                     "blast_human_aligned_bases_per_gb": bb / bases * 1e9 if bases else np.nan,
                     "n_guard_escape": int(e.eq(True).sum()) if e.notna().any() else np.nan,
                     "n_input_reads": n_reads, "input_bases": bases,
                     "n_input_reads_pass": denominators["n_input_reads_pass"],
                     "input_bases_pass": denominators["input_bases_pass"]})
    return rows


def _total(values):
    """Sum of a column's values, NaN when none has a value (a table without the column, or no read mapped)."""
    return float(values.sum(min_count=1))


def guard_escape(df):
    """True / False for each read Charon released, from the table's guard_escape, else from its compression and
    microbial_unique_prop with the guard thresholds (_GUARD); None where neither is known (other methods, a host-only
    index, reads not released)."""
    out = pd.Series(None, index=df.index, dtype=object)
    if has(df, "guard_escape"):
        values = df[column(df, "guard_escape")]
        known = values.notna() & (values.astype(str).str.strip() != "")
        out[known] = flag(df, "guard_escape")[known]
    elif has(df, "compression") and has(df, "microbial_unique_prop"):
        c, u = num(df, "compression"), num(df, "microbial_unique_prop")
        known = kept(df) & c.notna() & u.notna()
        out[known] = ((c < _GUARD["compression"]) & (u >= _GUARD["unique_prop"]))[known]
    return out


def pool(per_sample, groups=None):
    """Per method and category, summed over samples, with Wilson intervals on the rate per million reads; for all
    samples (group "all") and for each sample group ({sample: group}, e.g. the first 10 and the later 20 HPRC
    samples)."""
    rows = []
    for group, view in group_views(per_sample, groups or {}):
        for (method, category), g in view.groupby(["method", "category"], sort=False):
            k, n = g["n_reads"].sum(), g["n_input_reads"].sum()
            b, bases = g["bases"].sum(), g["input_bases"].sum()
            lo, hi = wilson(k, n)
            a = g["human_aligned_bases"].sum(min_count=1) if "human_aligned_bases" in g else np.nan
            bb = g["blast_human_aligned_bases"].sum(min_count=1) if "blast_human_aligned_bases" in g else np.nan
            rows.append({"group": group, "method": method, "category": category, "n_samples": len(g),
                         "n_reads": int(k), "n_input_reads": n, "per_million_reads": k / n * 1e6 if n else np.nan,
                         "per_million_lo": lo * 1e6, "per_million_hi": hi * 1e6,
                         "bases": b, "input_bases": bases, "bases_per_gb": b / bases * 1e9 if bases else np.nan,
                         "human_aligned_bases": a,
                         "human_aligned_bases_per_gb": a / bases * 1e9 if bases else np.nan,
                         "blast_human_aligned_bases": bb,
                         "blast_human_aligned_bases_per_gb": bb / bases * 1e9 if bases else np.nan,
                         "n_guard_escape": g["n_guard_escape"].sum(min_count=1) if "n_guard_escape" in g else np.nan,
                         "per_sample_median_reads": g["n_reads"].median(), "per_sample_min_reads": g["n_reads"].min(),
                         "per_sample_max_reads": g["n_reads"].max(),
                         "per_sample_median_per_million": g["per_million_reads"].median()})
    return pd.DataFrame(rows)


def count_by_band(reads, sample, method, denominators, quality_edges=QUALITY_EDGES, length_edges=LENGTH_EDGES):
    """Rows of categories_by_band.tsv for one sample and method: the kept reads per quality band and per length band
    (two separate stratifications, band_type quality / length) and category, with possible_human and
    confirmed_human. Every kept read is counted, passing the filter or not: a filtered read outside the BLAST sample
    is not_assessed (n_filtered_not_sampled says how many), a sampled one has its category (n_sampled), so the bands
    below the cutoff show what the sample saw; filtered_extrapolation.tsv scales those to the strata. Rates per
    million input reads and bases per Gb, as count_categories."""
    banded = add_bands(reads, quality_edges, length_edges, COLUMNS["read_mean_q"], COLUMNS["read_length"])
    length = num(banded, "read_length")
    n_reads, bases = denominators["n_input_reads"], denominators["input_bases"]
    rows = []
    for band_type, col, edges, prefix in (("quality", "quality_band", quality_edges, "q"),
                                          ("length", "length_band", length_edges, "len")):
        for name in band_order(edges, prefix) + ["na"]:
            in_band = banded[col] == name
            if name == "na" and not in_band.any():
                continue
            b = banded[in_band]
            groups = [(c, b["category"] == c) for c in CATEGORIES] + [
                ("possible_human", b["category"].isin(LEAK_CATEGORIES)),
                ("confirmed_human", b["category"] == "strong_human")]
            for category, mask in groups:
                k = int(mask.sum())
                kb = float(length[in_band][mask].sum())
                rows.append({"sample": sample, "method": method, "band_type": band_type, "band": name,
                             "category": category, "n_reads": k, "n_band": int(in_band.sum()),
                             "n_passing": int((mask & b["passes_filter"]).sum()),
                             "n_sampled": int((mask & b["sampled"]).sum()),
                             "n_filtered_not_sampled": int((mask & ~b["passes_filter"] & ~b["sampled"]).sum()),
                             "per_million_reads": k / n_reads * 1e6 if n_reads else np.nan,
                             "bases": kb, "bases_per_gb": kb / bases * 1e9 if bases else np.nan,
                             "n_input_reads": n_reads, "input_bases": bases})
    return rows


def pool_by_band(per_sample, groups=None):
    """categories_by_band.tsv summed over samples per group, with Wilson intervals on the rate per million."""
    rows = []
    for group, view in group_views(per_sample, groups or {}):
        for key, g in view.groupby(["method", "band_type", "band", "category"], sort=False):
            k, n = g["n_reads"].sum(), g["n_input_reads"].sum()
            lo, hi = wilson(k, n)
            rows.append({"group": group, **dict(zip(["method", "band_type", "band", "category"], key)),
                         "n_samples": len(g), "n_reads": int(k), "n_sampled": int(g["n_sampled"].sum()),
                         "n_filtered_not_sampled": int(g["n_filtered_not_sampled"].sum()), "n_input_reads": n,
                         "per_million_reads": k / n * 1e6 if n else np.nan, "per_million_lo": lo * 1e6,
                         "per_million_hi": hi * 1e6, "bases": g["bases"].sum(),
                         "bases_per_gb": g["bases"].sum() / g["input_bases"].sum() * 1e9
                         if g["input_bases"].sum() else np.nan})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------------------
# Human aligned bases and the guard escapes, by category and by leak tier

def aligned_frame(reads, sample, method):
    """One row per kept read with what the aligned-bases and guard tables need. reads: with assign_categories."""
    return pd.DataFrame({
        "sample": sample, "method": method, "category": reads["category"].values,
        "passes_filter": reads["passes_filter"].values,
        "leak_tier": num(reads, "leak_tier").values, "leak_tier1a": num(reads, "leak_tier1a").values,
        "human_aligned_frac": num(reads, "human_aligned_frac").values,
        "human_aligned_bases": num(reads, "human_aligned_bases").values,
        "blast_human_aligned_bases": num(reads, "blast_human_aligned_bases").values,
        "guard_escape": guard_escape(reads).values, "annot_class": annotation_label(reads).values})


def profile_frame(reads, sample, method):
    """One row per kept read with its category and profile, for plots of the reads themselves (e.g. GC against
    complexity per category and method). reads: with assign_categories. compression is Charon's own value, from
    Charon's report (Charon methods only); read_compression is the same measure for every method, from the pipeline's
    kept-read complexity step. Empty where the table lacks the column (read_gc: runs before the read-gc branch)."""
    out = pd.DataFrame({"sample": sample, "method": method, "read_id": reads[COLUMNS["read_id"]].values,
                        "category": reads["category"].values, "passes_filter": reads["passes_filter"].values})
    for name in PROFILE + ["compression"]:
        out[name] = num(reads, name).values
    return out


def annotation_label(df):
    """The annotation class of a read's best human alignment, no_human_alignment without one, not_annotated with one
    but no class (no --annotation)."""
    label = text(df, "annot_class")
    human = text(df, "human_aln_ref") != "" if has(df, "human_aln_ref") else \
        num(df, "human_aligned_bases").fillna(0) > 0
    return pd.Series(np.where(label != "", label, np.where(human, "not_annotated", "no_human_alignment")),
                     index=df.index)


def read_sets(frame):
    """(split, set, mask): each category with possible_human and confirmed_human, then the leak tiers (tierN: leak tier
    at least N, nested as the summary's num_leak_tierN; tier1a: leak_tier1a at least 1)."""
    cat = frame["category"]
    out = [("category", c, cat == c) for c in CATEGORIES]
    out += [("category", "possible_human", cat.isin(LEAK_CATEGORIES)), ("category", "confirmed_human", cat == "strong_human")]
    out += [("leak_tier", f"tier{k}", frame["leak_tier"] >= k) for k in (1, 2, 3, 4)]
    out += [("leak_tier", "tier1a", frame["leak_tier1a"] >= 1)]
    return out


def _quantile(values, q):
    return float(values.quantile(q)) if len(values) else np.nan


def aligned_stats(frame):
    """Rows of the aligned-bases table for one sample or pool of one method: per view (pass: reads passing the
    filter; all: every kept read) and read set (read_sets), the distribution of human_aligned_frac and
    human_aligned_bases over the reads that were mapped (n_mapped; an unmapped read is 0), and the BLAST-only bases."""
    rows = []
    for view, in_view in (("pass", frame["passes_filter"].astype(bool)), ("all", pd.Series(True, index=frame.index))):
        for split, name, mask in read_sets(frame):
            g = frame[in_view & mask]
            frac, bases = g["human_aligned_frac"].dropna(), g["human_aligned_bases"].dropna()
            blast = g["blast_human_aligned_bases"].dropna()
            rows.append({"view": view, "split": split, "set": name, "n_reads": len(g), "n_mapped": len(frac),
                         "frac_median": _quantile(frac, 0.5), "frac_p5": _quantile(frac, 0.05),
                         "frac_p95": _quantile(frac, 0.95), f"n_frac_gt_{FRAC_HIGH:g}": int((frac > FRAC_HIGH).sum()),
                         f"n_frac_lt_{FRAC_LOW:g}": int((frac < FRAC_LOW).sum()),
                         "bases_median": _quantile(bases, 0.5), "bases_p5": _quantile(bases, 0.05),
                         "bases_p95": _quantile(bases, 0.95), "human_aligned_bases": float(bases.sum()),
                         "n_blast_human_bases": len(blast), "blast_human_aligned_bases": float(blast.sum()),
                         "blast_bases_median": _quantile(blast, 0.5)})
    return rows


def guard_stats(frame):
    """Rows of the guard-escape table for one sample or pool of one method (only reads whose guard_escape is known:
    Charon's): per view and category (with possible_human and confirmed_human), the released reads and those escaping
    the guard (annot_class "all"), then the escapes per annotation class of their human alignment."""
    known = frame[frame["guard_escape"].notna()]
    rows = []
    if known.empty:
        return rows
    for view, in_view in (("pass", known["passes_filter"].astype(bool)), ("all", pd.Series(True, index=known.index))):
        for split, name, mask in read_sets(known):
            if split != "category":
                continue
            g = known[in_view & mask]
            escape = g["guard_escape"].eq(True)
            rows.append({"view": view, "category": name, "annot_class": "all", "n_reads": len(g),
                         "n_guard_escape": int(escape.sum()), "prop_guard_escape": escape.mean() if len(g) else np.nan})
            for cls, n in g.loc[escape, "annot_class"].value_counts().sort_index().items():
                rows.append({"view": view, "category": name, "annot_class": cls, "n_reads": len(g),
                             "n_guard_escape": int(n), "prop_guard_escape": n / len(g)})
    return rows


def aligned_tables(frames, groups=None):
    """(aligned per sample, aligned pooled, guard per sample, guard pooled) from the aligned_frame of every sample and
    method; pooled over all samples (group "all") and each sample group, from the reads themselves."""
    if not frames:
        return (pd.DataFrame(),) * 4
    frame = pd.concat(frames, ignore_index=True)
    out = [[], [], [], []]
    for (sample, method), g in frame.groupby(["sample", "method"], sort=False):
        out[0] += [{"sample": sample, "method": method, **r} for r in aligned_stats(g)]
        out[2] += [{"sample": sample, "method": method, **r} for r in guard_stats(g)]
    for group, view in group_views(frame, groups or {}):
        for method, g in view.groupby("method", sort=False):
            n = g["sample"].nunique()
            out[1] += [{"group": group, "method": method, "n_samples": n, **r} for r in aligned_stats(g)]
            out[3] += [{"group": group, "method": method, "n_samples": n, **r} for r in guard_stats(g)]
    return tuple(pd.DataFrame(rows) for rows in out)


def combinations(reads, sample, method):
    """Reads in each mapping x BLAST state x rule, for the reads passing the filter and for the sampled filtered."""
    view = np.where(reads["passes_filter"], "pass", np.where(reads["sampled"], "filtered_sampled", "filtered"))
    g = reads.assign(view=view).groupby(["view", "map_state", "blast_state", "rule", "category"]).size()
    return [{"sample": sample, "method": method, "view": v, "map_state": m, "blast_state": b, "rule": r,
             "category": c, "n_reads": int(n)} for (v, m, b, r, c), n in g.items()]


def load_strata(outdir, sample, method):
    """{stratum: n_reads} from the pipeline's <sample>_<method>_strata.csv (the kept reads of each stratum that are
    BLAST queries, i.e. the population of the stratified sample), or None if there is none."""
    path = os.path.join(outdir, sample, f"{sample}_{method}_strata.csv")
    if not os.path.exists(path):
        return None
    strata = pd.read_csv(path)
    return dict(zip(strata["stratum"].astype(str), strata["n_reads"]))


def extrapolate(reads, sample, method, strata=None):
    """The filtered reads of one sample and method. Those mapping only to non-human contigs are strong non-human
    without BLAST, counted directly (stratum "non_human_contig"). The rest are grouped by stratum (filter_stratum);
    in each, the categories of the sampled, assessed reads are scaled to the stratum's population, with a Wilson
    interval. The population is n_reads of the pipeline's strata table (strata: the kept reads that are BLAST
    queries, so unmapped reads only with --blast_unmapped); without one, every filtered read of the stratum that is not
    non-human-only. Reads of a stratum outside its population (not_in_blast_population) are not extrapolated to.
    The total over strata (stratum "all") has two intervals: lo/hi, the sums of the strata's Wilson bounds
    (conservative, and never empty when a category was not seen in the sample), and lo_normal/hi_normal, the
    stratified normal approximation with the finite population correction."""
    filtered = reads[~reads["passes_filter"]]
    if filtered.empty:
        return []
    source = "strata_table" if strata is not None else "per_read"
    base = {"sample": sample, "method": method, "population_from": source}
    rows = []
    nonhuman = filtered["map_state"] == "non_human"
    n_nonhuman = int(nonhuman.sum())
    if n_nonhuman:
        rows.append({**base, "stratum": "non_human_contig", "stratum_size": n_nonhuman, "n_sampled": 0,
                     "n_assessed": 0, "category": "strong_non_human", "n_category": n_nonhuman,
                     "estimate": float(n_nonhuman), "lo": float(n_nonhuman), "hi": float(n_nonhuman)})
    rest = filtered[~nonhuman & (filtered["map_state"] != "not_mapped")]
    totals = {c: [0.0, 0.0, 0.0, 0.0, 0.0] for c in CATEGORIES[:-1]}  # estimate, variance, unestimated, lo, hi
    outside_total = 0
    for name, g in rest.groupby("stratum"):
        size = int(strata.get(name, len(g))) if strata is not None else len(g)
        outside = max(len(g) - size, 0)
        outside_total += outside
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
            rows.append({**base, "stratum": name, "stratum_size": size, "not_in_blast_population": outside,
                         "n_sampled": int(g["sampled"].sum()), "n_assessed": n, "category": c, "n_category": k,
                         "estimate": est, "lo": lo, "hi": hi})
    for c, (est, var, unestimated, lo, hi) in totals.items():
        if c == "strong_non_human":
            est, lo, hi = (x + float(n_nonhuman) for x in (est, lo, hi))
        half = 1.96 * math.sqrt(var)
        rows.append({**base, "stratum": "all", "stratum_size": len(filtered),
                     "not_in_blast_population": outside_total, "n_sampled": int(rest["sampled"].sum()),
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
    """'chr11:8650123 MAPQ 3, 210/480 bp (44%) aligned, 97% id, fails tier 2 [primary]' for one side (human,
    nonhuman)."""
    ref = row.get(f"{side}_aln_ref", "")
    if not isinstance(ref, str) or ref == "":
        return ""
    ref_name = row.get(f"{side}_aln_ref_name")
    if isinstance(ref_name, str) and ref_name.startswith("chr"):
        shown = ref_name
    elif isinstance(ref_name, str) and ref_name not in ("", "non-human", ref):
        shown = f"{ref} ({ref_name})"
    else:
        shown = ref
    length, seq_length = row.get(f"{side}_aln_length"), row.get("seq_length")
    if seq_length is None or seq_length != seq_length:
        seq_length = row.get("read_length")
    prop, identity = row.get(f"{side}_aln_prop"), row.get(f"{side}_aln_identity")
    note = f"{shown}:{_fmt(row.get(f'{side}_aln_pos'))} MAPQ {_fmt(row.get(f'{side}_aln_mapq'))}"
    if length is not None and length == length:
        aligned = f"{_fmt(length)}/{_fmt(seq_length)} bp" if seq_length == seq_length and seq_length is not None \
            else f"{_fmt(length)} bp"
        if prop is not None and prop == prop:
            aligned += f" ({prop:.0%})"
        note += f", {aligned} aligned"
    if identity is not None and identity == identity:
        note += f", {identity:.0%} id"
    if side == "human":
        good = row.get("human_aln_good")
        if good is not None and good == good and good != "":
            good = str(good).strip().lower() in ("true", "1", "1.0") if not isinstance(good, bool) else good
            note += ", passes tier 2" if good else ", fails tier 2"
    kind = row.get(f"{side}_aln_type")
    if isinstance(kind, str) and kind:
        note += f" [{kind}]"
    return note


def hit_note(row, side):
    """'Escherichia coli 900 bits, 99% id, 95% cov (NZ_CP0001.1)' for the best hit of one side (human, nonhuman)."""
    bits = row.get(f"{side}_bitscore")
    if bits is None or bits != bits:
        return ""
    if side == "nonhuman":
        name = next((v for v in (row.get("nonhuman_name"), row.get("nonhuman_taxid")) if isinstance(v, str) and v), "")
        subject = row.get("nonhuman_acc")
    else:
        name = ""
        subject = row.get("human_hit")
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
    elif row.get("map_state") == "not_mapped":
        mm = "not mapped"
    else:
        mm = f"{row.get('map_state')} (no alignment details in the table)"
    if row.get("blast_state") == "B0":
        bl = "search failed" if row.get("not_assessed_reason") == "blast_failed" else "not searched"
    else:
        h, n = hit_note(row, "human"), hit_note(row, "nonhuman")
        bl = "; ".join([f"best human hit {h}" if h else "no human hit",
                        f"best non-human hit {n}" if n else "no non-human hit"])
    return f"minimap2: {mm} | BLAST: {bl} | {row.get('rule', '')}"


ALN_OUT = [f"{side}_aln_{f}" for side in ("human", "nonhuman") for f in ALN_FIELDS] + ["human_aln_good"]


def alignment_columns(df):
    """The best human and non-human alignment (human_aln_*, nonhuman_aln_*, human_aln_good). Tables without them
    (runs before paper-blast-scope) have only the primary alignment, which is put on the human or the non-human side
    by its contig, with type primary."""
    out = pd.DataFrame(index=df.index)
    if has(df, "human_aln_ref") or has(df, "nonhuman_aln_ref"):
        for name in ALN_OUT:
            col = column(df, name)
            out[name] = df[col] if col is not None else np.nan
        return out
    ref_name = text(df, "ref_name")
    mapped = ~flag(df, "unmapped") & (text(df, "ref") != "")
    is_nonhuman = ref_name.isin(NON_HUMAN_REF_NAMES)
    primary = {"ref": text(df, "ref"), "ref_name": ref_name, "pos": num(df, "pos"), "mapq": num(df, "mapq"),
               "length": num(df, "query_end") - num(df, "query_start"), "prop": num(df, "total_aligned_prop"),
               "identity": num(df, "identity"), "type": pd.Series("primary", index=df.index)}
    for side, mask in (("human", mapped & ~is_nonhuman), ("nonhuman", mapped & is_nonhuman)):
        for name in ALN_FIELDS:
            empty = "" if name in ("ref", "ref_name", "type") else np.nan
            out[f"{side}_aln_{name}"] = primary[name].where(mask, empty)
    good = df["map_state"] == "human_good" if "map_state" in df.columns else pd.Series(False, index=df.index)
    out["human_aln_good"] = good.astype(object).where(mapped & ~is_nonhuman, np.nan)
    return out


READ_COLUMNS = ["map_state", "blast_state", "category", "rule", "not_assessed_reason", "passes_filter", "sampled",
                "stratum", "blast_tests_differ"]
BLAST_OUT = ["blast_human_pass", "blast_human_specific", "human_bitscore", "human_qcov", "human_pident", "human_hit",
             "nonhuman_bitscore", "nonhuman_qcov", "nonhuman_pident", "nonhuman_taxid", "nonhuman_name",
             "nonhuman_acc"]
PROFILE = ["read_length", "read_mean_q", "read_compression", "read_gc"]


def read_level(tables):
    """One row per read from per-read tables with assign_categories ({source: table}: the methods' tables, then the
    truth check): the mapping, BLAST and category of a read describe the read, not the method, so the row of the first
    source with an assessed category is taken. category_conflict marks reads whose category differs between sources
    (e.g. BLAST skipped for one method)."""
    frames = []
    for order, (source, df) in enumerate(tables.items()):
        if df is None or df.empty:
            continue
        f = pd.DataFrame({"read_id": df[COLUMNS["read_id"]].values}, index=df.index)
        for c in READ_COLUMNS:
            f[c] = df[c]
        for c in BLAST_OUT + PROFILE + ["seq_length", "not_kept_by"]:
            col = column(df, c)
            f[c] = df[col] if col is not None else np.nan
        f = f.join(alignment_columns(df))
        f["_order"] = order + 1000 * (df["category"] == "not_assessed").astype(int)
        frames.append(f)
    if not frames:
        return pd.DataFrame(columns=["read_id"] + READ_COLUMNS).set_index("read_id")
    allrows = pd.concat(frames, ignore_index=True)
    conflict = allrows[allrows["category"] != "not_assessed"].groupby("read_id")["category"].nunique() > 1
    # not_kept_by is only in the truth check: keep it whichever row is taken
    not_kept_by = allrows.dropna(subset=["not_kept_by"]).drop_duplicates("read_id").set_index("read_id")["not_kept_by"]
    best = allrows.sort_values("_order", kind="stable").drop_duplicates("read_id").drop(columns="_order")
    best["category_conflict"] = best["read_id"].map(conflict).eq(True)
    best["not_kept_by"] = best["read_id"].map(not_kept_by)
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
                    v = pd.to_numeric(g[p], errors="coerce").dropna()
                    empty = v.empty
                    row[f"median_{p}"] = np.nan if empty else v.median()
                    row[f"q25_{p}"] = np.nan if empty else v.quantile(0.25)
                    row[f"q75_{p}"] = np.nan if empty else v.quantile(0.75)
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
    ap.add_argument("--min_blast_cov", type=float, default=80,
                    help="as the pipeline's --blast_min_cov (used only without a blast_human_pass column)")
    ap.add_argument("--min_blast_pident", type=float, default=90,
                    help="as the pipeline's --blast_min_pident (used only without a blast_human_pass column)")
    ap.add_argument("--bitscore_ratio", type=float, default=1.1,
                    help="R, as the pipeline's --blast_bitscore_ratio: the strong-human test (used only without a "
                         "blast_human_specific column) and the B4-B6 labels")
    ap.add_argument("--min_mapq", type=int, default=10, help="tier 2 MAPQ (used only without a map_state column)")
    ap.add_argument("--min_aligned_prop", type=float, default=0.5,
                    help="tier 2 aligned proportion (used only without a map_state column)")
    ap.add_argument("--min_qual", type=float, default=7,
                    help="the filter, as --min_eval_qual (used only without a passes_filter column)")
    ap.add_argument("--min_length", type=int, default=140,
                    help="the filter (used only without a passes_filter column)")
    ap.add_argument("--per_read_kinds", nargs="+", default=["leaks"],
                    help="the per-read tables of each method with mapping and BLAST, first found used (default leaks). "
                         "The truth check (<sample>_truth_check) is read too when it exists")
    truth = ap.add_mutually_exclusive_group()
    truth.add_argument("--truth_tsv", help="read_id<TAB>label (e.g. read2truth.ont.tsv), for the disagreement table")
    truth.add_argument("--truth_all_human", action="store_true",
                       help="every read is human (HPRC), for the disagreement table")
    ap.add_argument("--truth_curated_tsv", help="read_id<TAB>label, curated labels (e.g. read2truth.ont.curated.tsv)")
    ap.add_argument("--human_labels", nargs="+", default=["human"])
    ap.add_argument("--quality_bands", nargs="+", type=float, default=QUALITY_EDGES,
                    help="quality band edges of categories_by_band.tsv (default 7 8 9 10)")
    ap.add_argument("--length_bands", nargs="+", type=float, default=LENGTH_EDGES,
                    help="length band edges of categories_by_band.tsv (default 70 140 500 1000)")
    ap.add_argument("--guard_compression", type=float, default=_GUARD["compression"],
                    help="Charon's guard compression threshold, for guard_escape on tables without that column "
                         "(default 0.25, single-end reads; 0.3 for pairs)")
    ap.add_argument("--guard_unique_prop", type=float, default=_GUARD["unique_prop"],
                    help="Charon's guard microbial-unique share threshold, as --guard_compression (default 0.3)")
    add_group_args(ap)
    args = ap.parse_args()
    if args.bitscore_ratio < 1:
        ap.error("--bitscore_ratio must be at least 1")
    _CUTOFFS.update(min_qual=args.min_qual, min_length=args.min_length)
    _GUARD.update(compression=args.guard_compression, unique_prop=args.guard_unique_prop)
    samples = args.samples or discover_samples(args.outdir)
    os.makedirs(args.results, exist_ok=True)
    params = dict(min_cov=args.min_blast_cov, min_pident=args.min_blast_pident, ratio=args.bitscore_ratio,
                  min_mapq=args.min_mapq, min_aligned_prop=args.min_aligned_prop, min_qual=args.min_qual,
                  min_length=args.min_length)
    truth_tab = load_truth(args.truth_tsv, set(args.human_labels)) if args.truth_tsv else None
    curated = load_truth(args.truth_curated_tsv, set(args.human_labels)) if args.truth_curated_tsv else None

    groups = load_groups(args, samples)
    per_sample, combos, extrap, leaked_all, by_band, aligned, profiles = [], [], [], [], [], [], []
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
            denominators = load_denominators(args.outdir, sample, method, calls)
            per_sample += count_categories(reads, sample, method, denominators)
            by_band += count_by_band(reads, sample, method, denominators, args.quality_bands, args.length_bands)
            combos += combinations(reads, sample, method)
            aligned.append(aligned_frame(reads, sample, method))
            profiles.append(profile_frame(reads, sample, method))
            extrap += extrapolate(reads, sample, method, load_strata(args.outdir, sample, method))
            differ = int(df["blast_tests_differ"].sum())
            if differ:
                print(f"{sample} {method}: for {differ} reads the pipeline's blast_human_pass/blast_human_specific "
                      f"(used) differ from --min_blast_cov/--min_blast_pident/--bitscore_ratio given here")
        if not tables:
            continue
        truth_check = load_truth_check(args.outdir, sample)
        sources = dict(tables)
        if truth_check is not None:
            sources["truth_check"] = assign_categories(truth_check, **params)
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
            dis = disagreement_table(sample, calls_by_method, read_level(sources), sample_truth, curated)
            os.makedirs(os.path.join(args.results, "disagreements"), exist_ok=True)
            path = os.path.join(args.results, "disagreements", f"{sample}_disagreements.tsv.gz")
            dis.to_csv(path, sep="\t", index=False)
            print(f"{sample}: {len(dis)} reads where a method disagrees with the truth -> {path}")

    if not per_sample:
        raise SystemExit("no per-read tables found")
    per_sample = pd.DataFrame(per_sample)
    per_sample.to_csv(os.path.join(args.results, "categories_per_sample.tsv"), sep="\t", index=False)
    pool(per_sample, groups).to_csv(os.path.join(args.results, "categories_pooled.tsv"), sep="\t", index=False)
    by_band = pd.DataFrame(by_band)
    by_band.to_csv(os.path.join(args.results, "categories_by_band.tsv"), sep="\t", index=False)
    pool_by_band(by_band, groups).to_csv(os.path.join(args.results, "categories_by_band_pooled.tsv"), sep="\t",
                                         index=False)
    pd.DataFrame(combos).to_csv(os.path.join(args.results, "combinations.tsv"), sep="\t", index=False)
    names = ["aligned_bases_per_sample.tsv", "aligned_bases_pooled.tsv", "guard_escape_per_sample.tsv",
             "guard_escape_pooled.tsv"]
    for name, table in zip(names, aligned_tables(aligned, groups)):
        table.to_csv(os.path.join(args.results, name), sep="\t", index=False)
    pd.DataFrame(extrap).to_csv(os.path.join(args.results, "filtered_extrapolation.tsv"), sep="\t", index=False)
    pd.concat(profiles, ignore_index=True).to_csv(os.path.join(args.results, "category_reads.tsv.gz"), sep="\t",
                                                  index=False)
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
