#!/usr/bin/env python3
"""Charon's per-read scores, why a read was left uncalled, and the strata of the uncalled reads' BLAST sample.

Shared by evaluate.py (the <prefix>_scores table of every read) and uncalled.py (the uncalled reads' table and BLAST
strata), so both use one rule.

- uncalled_reason of a read Charon left uncalled (status U): "guard" if it meets Charon's low-complexity guard
  (v1.2.0+: compression below --low_complexity_compression and a microbial-unique share below
  --low_complexity_unique_prop; such a read would otherwise have been called microbial), else "low_confidence". Charon
  does not report the reason, so it is recomputed from the report's compression and microbial_unique_prop with the
  thresholds of the run. A U read meeting the guard condition is "guard" whether or not it would also have failed the
  confidence test (the report cannot tell). With a host-only index there is no microbial category and no guard: every
  U read is "low_confidence". Empty for reads that are not U.
- guard_escape of a read Charon released (called microbial): its compression is below the guard's threshold but its
  microbial-unique share is not, so the guard (which needs both) let it through. Report only: the guard is unchanged.
- confidence_band: conf<lo>-<hi> or conf<last>+ for edges such as 2,4,7 (conf0-2, conf2-4, conf4-7, conf7+), each band
  [lo, hi). Empty without a confidence (filtered reads).
- uncalled_stratum: <confidence_band>_<uncalled_reason>, for the U reads passing the evaluation filter.
"""
import math

import numpy as np
import pandas as pd

import blast_scope

# Charon's guard defaults (charon dehost, v1.2.0): single-end reads, and read pairs
GUARD_DEFAULTS = {False: (0.25, 0.3), True: (0.3, 0.3)}
REASONS = ["low_confidence", "guard"]
DEFAULT_CONFIDENCE_EDGES = [2, 4, 7]

# the columns of the scores table, in order; the per-category columns (p_<cat>, <cat>_num_hits, <cat>_prop,
# <cat>_unique_prop) follow the Charon columns, then the read's own length and quality and the filter
SCORE_ID_COLUMNS = ["read_id", "sample_id", "classifier", "status", "call"]
CHARON_SCORE_COLUMNS = ["length", "mean_quality", "num_hashes", "confidence", "compression"]
READ_COLUMNS = ["read_length", "read_mean_q", "passes_filter", "filter_stratum"]


def parse_edges(text):
    """Confidence band edges from "2,4,7" (or a list); sorted, positive, unique."""
    if text is None or text == "":
        return list(DEFAULT_CONFIDENCE_EDGES)
    values = text if isinstance(text, (list, tuple)) else str(text).split(",")
    return sorted({float(v) for v in values if str(v).strip() != "" and float(v) > 0})


def confidence_band(values, edges):
    """The band of each confidence (a Series); None where it is missing."""
    edges = parse_edges(edges)
    out = []
    for v in pd.to_numeric(values, errors="coerce"):
        out.append(None if v is None or (isinstance(v, float) and math.isnan(v)) else blast_scope.band(v, edges, "conf"))
    return pd.Series(out, index=values.index, dtype=object)


def confidence_bands(edges):
    """Every band name, in order."""
    edges = parse_edges(edges)
    return [blast_scope.band(v, edges, "conf") for v in [0] + edges]


def uncalled_strata(edges):
    """Every uncalled stratum name, in order (confidence band, then reason)."""
    return [f"{b}_{r}" for b in confidence_bands(edges) for r in REASONS]


def guard_thresholds(charon_args="", paired=False, compression=None, unique_prop=None):
    """(compression, unique_prop) of Charon's guard: given values, else those in the run's charon_args
    (--low_complexity_compression / --low_complexity_unique_prop), else Charon's defaults for the read type."""
    default_c, default_u = GUARD_DEFAULTS[bool(paired)]
    tokens = (charon_args or "").replace("=", " ").split()

    def from_args(name):
        for i, token in enumerate(tokens[:-1]):
            if token == name:
                return float(tokens[i + 1])
        return None

    c = compression if compression is not None else from_args("--low_complexity_compression")
    u = unique_prop if unique_prop is not None else from_args("--low_complexity_unique_prop")
    return (default_c if c is None else float(c)), (default_u if u is None else float(u))


def uncalled_reason(df, guard_compression, guard_unique_prop):
    """guard / low_confidence for each U read, None for the others (see the module docstring)."""
    uncalled = df["status"] == "U"
    if "microbial_unique_prop" in df.columns and guard_compression > 0:
        compression = pd.to_numeric(df["compression"], errors="coerce")
        unique = pd.to_numeric(df["microbial_unique_prop"], errors="coerce")
        guard = (compression < guard_compression) & (unique < guard_unique_prop)
    else:
        guard = pd.Series(False, index=df.index)
    reason = np.where(guard, "guard", "low_confidence")
    return pd.Series(np.where(uncalled, reason, None), index=df.index, dtype=object)


def guard_escape(df, guard_compression, guard_unique_prop):
    """For each read Charon released (called microbial): True if its compression is below the guard's threshold but
    its microbial-unique share is at least the guard's threshold, so it passed the low-complexity guard (which needs
    both conditions to hold a read back) although it is low-complexity. False for the other released reads, empty
    for the reads not released, and for every read without a guard (a host-only index has no microbial category)."""
    out = pd.Series(None, index=df.index, dtype=object)
    released = df["classification"].fillna("").astype(str) == "microbial" if "classification" in df.columns \
        else pd.Series(False, index=df.index)
    if "microbial_unique_prop" not in df.columns or "compression" not in df.columns or not guard_compression > 0:
        return out
    compression = pd.to_numeric(df["compression"], errors="coerce")
    unique = pd.to_numeric(df["microbial_unique_prop"], errors="coerce")
    escape = (compression < guard_compression) & (unique >= guard_unique_prop)
    out[released] = escape[released].astype(bool)
    return out

def category_columns(df):
    """The per-category score columns of a Charon table, in the order of the categories."""
    categories = [c[2:] for c in df.columns if c.startswith("p_")]
    out = []
    for category in categories:
        out += [c for c in (f"p_{category}", f"{category}_num_hits", f"{category}_prop", f"{category}_unique_prop")
                if c in df.columns]
    return out


def add_scores(df, classifier, guard_compression, guard_unique_prop, edges):
    """Add call, uncalled_reason, confidence_band and uncalled_stratum to a Charon table (evaluate.load_charon_output,
    with read quals and the filter already added)."""
    df["call"] = df[classifier] if classifier in df.columns else df["classification"]
    df["uncalled_reason"] = uncalled_reason(df, guard_compression, guard_unique_prop)
    df["confidence_band"] = confidence_band(df["confidence"], edges)
    passing = df["passes_filter"] if "passes_filter" in df.columns else pd.Series(True, index=df.index)
    stratum = df["confidence_band"].fillna("conf?") + "_" + df["uncalled_reason"].fillna("")
    df["uncalled_stratum"] = stratum.where((df["status"] == "U") & passing.astype(bool), None)
    return df


def scores_table(df):
    """The scores table: one row per read of Charon's report, the score columns only."""
    columns = SCORE_ID_COLUMNS + CHARON_SCORE_COLUMNS + category_columns(df) + \
        ["uncalled_reason", "confidence_band"] + READ_COLUMNS
    out = df[[c for c in columns if c in df.columns]].copy()
    # floats as float32: the scores need no more, and the table has a row per read
    for column in out.columns:
        if out[column].dtype == np.float64 and column not in ("read_mean_q",):
            out[column] = out[column].astype(np.float32)
    return out
