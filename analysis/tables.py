"""Reading the per-sample tables the pipeline writes, for the analysis scripts.

evaluate.py writes each table as Parquet when pyarrow is installed and as gzipped CSV otherwise, so a table is looked
for in both forms: <outdir>/<sample>/<sample>_<classifier>_<kind>.parquet or .csv.gz.
"""
import glob
import os

import pandas as pd


def table_path(outdir, sample, classifier, kind):
    """The path of a per-sample table (kind: calls, leaks), or None if there is none."""
    base = os.path.join(outdir, sample, f"{sample}_{classifier}_{kind}")
    for ext in (".parquet", ".csv.gz", ".csv"):
        if os.path.exists(base + ext):
            return base + ext
    return None


def read_table(path, columns=None):
    if path.endswith(".parquet"):
        return pd.read_parquet(path, columns=columns)
    return pd.read_csv(path, usecols=columns, low_memory=False)


def read_sample_table(outdir, sample, classifier, kind, columns=None):
    """A per-sample table as a DataFrame, or None (with a message) if it is missing."""
    path = table_path(outdir, sample, classifier, kind)
    if path is None:
        print(f"skip {sample} {classifier}: no {kind} table in {os.path.join(outdir, sample)}")
        return None
    return read_table(path, columns)


def summary_paths(outdir):
    """Every per-sample summary of a run: <outdir>/<sample>/<sample>_<classifier>_summary.csv."""
    return sorted(glob.glob(os.path.join(outdir, "*", "*_summary.csv")))
