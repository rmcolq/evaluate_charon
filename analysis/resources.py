#!/usr/bin/env python3
"""Run time and peak memory of each method, from a run's execution trace.

Reads `<outdir>/pipeline_info/<date>/execution_trace.txt` (Nextflow's trace; give several to pool runs) and, for the
processes that run the methods (run_charon, run_deacon, run_nohuman by default), writes one row per method: how many
samples, and the median and maximum wall time (realtime), CPU use (%cpu) and peak resident memory (peak_rss) per
sample. The method is the second word of the task tag ("<sample> <method>"), so the full and host-only Charon indexes,
and deacon's two settings, are told apart. Only completed tasks count; retried attempts are left out.

  analysis/resources.py --trace out/pipeline_info/*/execution_trace.txt --results results/resources
"""
import argparse
import os
import re

import pandas as pd

UNITS = {"B": 1, "KB": 1024, "MB": 1024 ** 2, "GB": 1024 ** 3, "TB": 1024 ** 4}
TIME_UNITS = {"ms": 0.001, "s": 1, "m": 60, "h": 3600, "d": 86400}


def to_seconds(value):
    """Nextflow durations, e.g. '1h 2m 3s', '2.5s', '300ms'."""
    if not isinstance(value, str) or value in ("-", ""):
        return float("nan")
    return sum(float(n) * TIME_UNITS[u] for n, u in re.findall(r"([\d.]+)\s*(ms|s|m|h|d)", value))


def to_gb(value):
    """Nextflow memory, e.g. '1.2 GB', '512 MB'."""
    m = re.match(r"([\d.]+)\s*([KMGT]?B)", str(value))
    return float(m.group(1)) * UNITS[m.group(2)] / 1024 ** 3 if m else float("nan")


def to_percent(value):
    m = re.match(r"([\d.]+)%", str(value))
    return float(m.group(1)) if m else float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trace", nargs="+", required=True, help="execution_trace.txt file(s)")
    ap.add_argument("--processes", nargs="+", default=["run_charon", "run_deacon", "run_nohuman"],
                    help="processes that run a method (the last part of the process name)")
    ap.add_argument("--results", default="results/resources")
    args = ap.parse_args()

    trace = pd.concat([pd.read_csv(p, sep="\t") for p in args.trace], ignore_index=True)
    trace["short"] = trace["process"].astype(str).str.split(":").str[-1]
    trace = trace[trace["short"].isin(args.processes) & (trace["status"] == "COMPLETED")].copy()
    if trace.empty:
        raise SystemExit("no completed tasks of " + ", ".join(args.processes))
    tag = trace["tag"].astype(str).str.split()
    trace["sample"] = tag.str[0]
    # run_nohuman has a single method, named after it
    trace["method"] = [t[1] if len(t) > 1 else s.replace("run_", "") for t, s in zip(tag, trace["short"])]
    trace["hours"] = trace["realtime"].map(to_seconds) / 3600
    trace["peak_rss_gb"] = trace["peak_rss"].map(to_gb)
    trace["cpu_percent"] = trace["%cpu"].map(to_percent)

    rows = []
    for method, g in trace.groupby("method"):
        rows.append({"method": method, "n_samples": g["sample"].nunique(),
                     "median_hours": g["hours"].median(), "max_hours": g["hours"].max(),
                     "median_cpu_percent": g["cpu_percent"].median(),
                     "median_peak_rss_gb": g["peak_rss_gb"].median(), "max_peak_rss_gb": g["peak_rss_gb"].max()})
    out = pd.DataFrame(rows)
    os.makedirs(args.results, exist_ok=True)
    out.to_csv(os.path.join(args.results, "method_resources.tsv"), sep="\t", index=False)
    trace[["sample", "method", "short", "hours", "cpu_percent", "peak_rss_gb"]].to_csv(
        os.path.join(args.results, "task_resources.tsv"), sep="\t", index=False)
    print(out.round(3).to_string(index=False))
    print(f"wrote {args.results}/method_resources.tsv and task_resources.tsv")


if __name__ == "__main__":
    main()
