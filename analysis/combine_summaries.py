#!/usr/bin/env python3
"""Combine the per-sample summaries of a run, and pool them per method with 95% confidence intervals.

Reads every `<outdir>/<sample>/<sample>_<method>_summary.csv` (one row each; columns end in `_<method>`) and writes:

  * per_sample.tsv     one row per sample and method, the method suffix dropped from the column names, so methods
                       line up column by column
  * missing.tsv        only when some method has no summary for a sample that another method has (a task that
                       failed and was ignored): one row per method and missing sample. The totals of such methods are
                       over different samples, so the run should be completed or the comparison restricted first.
  * method_totals.tsv  one row per method and view (all reads, and _pass: the reads passing --min_eval_qual and
                       --min_eval_length): counts summed over samples, then pooled leak rates per million reads and per
                       kept read, each with a 95% Wilson interval, and the spread of the per-sample rates (median,
                       min, max). A tier that was not assessed in some sample (no mapping or BLAST) is left empty.

Pooling treats every read as an independent trial, which ignores differences between samples; the per-sample
median and range show how much the samples differ.

  analysis/combine_summaries.py --outdir out --results results/summary
"""
import argparse
import math
import os
import re
import sys

import pandas as pd

from tables import summary_paths

COUNTS = ["num_reads", "num_host", "num_microbial", "num_unclassified", "num_filtered", "num_missing",
          "num_leak_tier1", "num_leak_tier2", "num_leak_tier3", "num_leak_tier4", "num_tier2_blast_searched"]


def wilson(k, n, z=1.96):
    """95% Wilson interval for k successes in n trials."""
    if n is None or n == 0 or k != k:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return max(0.0, (c - h) / d), min(1.0, (c + h) / d)


def load(outdir):
    """One row per sample and method, columns without the method suffix."""
    rows = []
    for path in summary_paths(outdir):
        sample_dir = os.path.basename(os.path.dirname(path))
        m = re.match(rf"^{re.escape(sample_dir)}_(.+)_summary\.csv$", os.path.basename(path))
        if not m:
            continue
        method = m.group(1)
        row = pd.read_csv(path).iloc[0].to_dict()
        out = {"sample": row.get("sample_id", sample_dir), "method": method}
        for key, value in row.items():
            if key == "sample_id":
                continue
            out[key[: -len(f"_{method}")] if key.endswith(f"_{method}") else key] = value
        rows.append(out)
    return pd.DataFrame(rows)


def missing(per_sample):
    """[method, sample] for every sample that has a summary for some method but not for this one."""
    samples = set(per_sample["sample"])
    rows = [{"method": method, "sample": sample}
            for method, group in per_sample.groupby("method")
            for sample in sorted(samples - set(group["sample"]))]
    return pd.DataFrame(rows, columns=["method", "sample"])


def totals(per_sample):
    rows = []
    for (method, ), group in per_sample.groupby(["method"]):
        for view in ("", "_pass"):
            if f"num_reads{view}" not in group or group[f"num_reads{view}"].isna().all():
                continue
            row = {"method": method, "view": "all reads" if not view else "passing eval filter",
                   "n_samples": len(group)}
            for name in COUNTS:
                col = f"{name}{view}"
                values = group[col] if col in group else pd.Series(dtype=float)
                # a count missing in any sample (not assessed there) leaves the total undefined
                row[name] = values.sum() if len(values) and values.notna().all() else float("nan")
            n, kept = row["num_reads"], row["num_microbial"]
            for tier in (1, 2, 3, 4):
                k = row[f"num_leak_tier{tier}"]
                lo, hi = wilson(k, n)
                row[f"leaks_per_million_tier{tier}"] = k / n * 1e6 if n and k == k else float("nan")
                row[f"leaks_per_million_tier{tier}_lo"] = lo * 1e6
                row[f"leaks_per_million_tier{tier}_hi"] = hi * 1e6
                if tier > 1:
                    lo, hi = wilson(k, kept)
                    row[f"leaks_per_kept_tier{tier}"] = k / kept if kept and k == k else float("nan")
                    row[f"leaks_per_kept_tier{tier}_lo"] = lo
                    row[f"leaks_per_kept_tier{tier}_hi"] = hi
                per = group.get(f"leaks_per_million_tier{tier}{view}")
                if per is not None and per.notna().any():
                    row[f"per_sample_median_tier{tier}"] = per.median()
                    row[f"per_sample_min_tier{tier}"] = per.min()
                    row[f"per_sample_max_tier{tier}"] = per.max()
            for name in ("host", "microbial", "unclassified", "filtered", "missing"):
                row[f"prop_{name}"] = row[f"num_{name}"] / n if n and row[f"num_{name}"] == row[f"num_{name}"] else float("nan")
            complete = group.get(f"blast_complete{view}")
            row["blast_complete_all_samples"] = bool(complete.astype(str).eq("True").all()) if complete is not None else None
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="out", help="pipeline output directory")
    ap.add_argument("--results", default="results/summary", help="where to write tables")
    args = ap.parse_args()
    per_sample = load(args.outdir)
    if per_sample.empty:
        raise SystemExit(f"no *_summary.csv under {args.outdir}/*/")
    os.makedirs(args.results, exist_ok=True)
    per_sample.to_csv(os.path.join(args.results, "per_sample.tsv"), sep="\t", index=False)
    gaps = missing(per_sample)
    gaps_path = os.path.join(args.results, "missing.tsv")
    if len(gaps):
        gaps.to_csv(gaps_path, sep="\t", index=False)
        print(f"WARNING: {len(gaps)} sample/method summaries are missing, so these methods are pooled over different "
              f"samples (see {gaps_path}):", file=sys.stderr)
        for method, group in gaps.groupby("method"):
            print(f"  {method}: {', '.join(group['sample'])}", file=sys.stderr)
    elif os.path.exists(gaps_path):
        os.remove(gaps_path)
    method_totals = totals(per_sample)
    method_totals.to_csv(os.path.join(args.results, "method_totals.tsv"), sep="\t", index=False)
    show = ["method", "view", "n_samples", "num_reads", "num_microbial", "num_leak_tier2", "leaks_per_million_tier2",
            "leaks_per_million_tier2_lo", "leaks_per_million_tier2_hi", "num_leak_tier3", "leaks_per_million_tier3"]
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(method_totals[[c for c in show if c in method_totals]].to_string(index=False))
    print(f"wrote {args.results}/per_sample.tsv and method_totals.tsv")


if __name__ == "__main__":
    main()
