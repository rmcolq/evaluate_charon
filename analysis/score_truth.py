#!/usr/bin/env python3
"""Score every method against per-read truth: how much human sequence each keeps, and how much microbial sequence.

For datasets where each read's origin is known (the Hall et al. simulated and artificial mixtures). Reads the
per-read calls the pipeline writes (`<outdir>/<sample>/<sample>_<method>_calls.parquet` or `.csv.gz`) and joins them
to the truth, so unlike the leak tiers it needs no mapping or BLAST and also counts human reads that do not map.

A method keeps the reads it calls microbial (for Charon host-only, those it calls non_host). Every read of the truth
ends up in one of: kept, removed (called host), unclassified (Charon U), filtered (Charon F) or missing (not in the
method's output). Writes truth_scores.tsv, one row per sample, method and truth class (human, microbial, chimera),
with counts, the share kept and its 95% Wilson interval; with --by_source, also one row per source (e.g. species).

  human kept      = true leakage: human reads left in what the method keeps
  microbial kept  = recall: microbial reads the method keeps

Truth is either a read_id<TAB>label table (e.g. read2truth.ont.tsv; label "human" is human, anything else
microbial) or simulated read headers (Badread `@<id> <acc>,<strand>,<start>-<end> ...`, or an accession in the read
id for simulated Illumina pairs), classified by accession.

  analysis/score_truth.py --outdir out --samples artificial_ont --classifiers charon charon_host_only deacon nohuman \\
      --truth_tsv read2truth.ont.tsv
  zcat metagenome.ont.fq.gz | awk 'NR%4==1' > metagenome.headers
  analysis/score_truth.py --outdir out --samples simulated_ont --classifiers charon deacon --headers metagenome.headers
"""
import argparse
import math
import os

import pandas as pd

from tables import read_sample_table

# The human accessions of the Hall et al. simulated metagenomes: KOREF chromosomes and unplaced contigs
HUMAN_PREFIXES = ("CM0356", "CM0357", "JAHRJT")
CLASSES = ("human", "microbial", "chimera")
FATES = ("kept", "removed", "unclassified", "filtered", "missing")


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return max(0.0, (c - h) / d), min(1.0, (c + h) / d)


def strip_mate(ids):
    return ids.astype(str).str.replace(r"/[12]$", "", regex=True)


def truth_from_tsv(path, human_labels):
    t = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["read_id", "source"], dtype=str)
    t["truth"] = t["source"].isin(human_labels).map({True: "human", False: "microbial"})
    return t


def truth_from_headers(path, human_prefixes):
    """Truth from simulated read headers, one per line. A Badread chimera of human and microbial pieces is 'chimera'."""
    rows = []
    with open(path) as f:
        for line in f:
            parts = line[1:].split()
            if not parts:
                continue
            segs = [p.split(",")[0] for p in parts[1:] if "strand" in p]
            if not segs:  # accession in the read id: @<acc>-<n>/1
                segs = [parts[0].rsplit("/", 1)[0].rsplit("-", 1)[0]]
            accs = [s.split("|")[-1] for s in segs]
            human = [a.startswith(human_prefixes) for a in accs]
            truth = "human" if all(human) else "chimera" if any(human) else "microbial"
            rows.append((parts[0], accs[0], truth))
    return pd.DataFrame(rows, columns=["read_id", "source", "truth"])


def fates(calls):
    """read_id -> fate, from a calls table (status C/U/F, classification human/microbial)."""
    status = calls["status"].astype(str)
    classification = calls["classification"].fillna("").astype(str)
    fate = pd.Series("unclassified", index=calls.index)
    fate[(status == "C") & (classification == "microbial")] = "kept"
    fate[(status == "C") & (classification == "human")] = "removed"
    fate[status == "F"] = "filtered"
    by_read = pd.Series(fate.values, index=strip_mate(calls["read_id"]))
    return by_read[~by_read.index.duplicated()]


def score(truth, fate_by_read, group_cols):
    joined = truth.assign(fate=truth["read_id"].map(fate_by_read).fillna("missing"))
    rows = []
    for key, group in joined.groupby(group_cols):
        key = key if isinstance(key, tuple) else (key,)
        n = len(group)
        counts = group["fate"].value_counts()
        row = dict(zip(group_cols, key))
        row["n_reads"] = n
        for fate in FATES:
            row[f"n_{fate}"] = int(counts.get(fate, 0))
        lo, hi = wilson(row["n_kept"], n)
        row.update({"prop_kept": row["n_kept"] / n if n else float("nan"), "prop_kept_lo": lo, "prop_kept_hi": hi})
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="out", help="pipeline output directory")
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--classifiers", nargs="+", required=True)
    truth_arg = ap.add_mutually_exclusive_group(required=True)
    truth_arg.add_argument("--truth_tsv", help="read_id<TAB>label table (one for all --samples)")
    truth_arg.add_argument("--headers", help="simulated read headers, one per line (one for all --samples)")
    ap.add_argument("--human_labels", nargs="+", default=["human"], help="labels of human reads in --truth_tsv")
    ap.add_argument("--human_prefixes", nargs="+", default=list(HUMAN_PREFIXES),
                    help="accession prefixes of human sequences in --headers")
    ap.add_argument("--by_source", action="store_true", help="also score each source (label or accession)")
    ap.add_argument("--results", default="results/truth", help="where to write truth_scores.tsv")
    args = ap.parse_args()

    truth = truth_from_tsv(args.truth_tsv, set(args.human_labels)) if args.truth_tsv else \
        truth_from_headers(args.headers, tuple(args.human_prefixes))
    truth["read_id"] = strip_mate(truth["read_id"])
    truth = truth.drop_duplicates("read_id")
    print(f"truth: {len(truth)} reads ({', '.join(f'{c} {n}' for c, n in truth['truth'].value_counts().items())})")

    rows = []
    for sample in args.samples:
        for clf in args.classifiers:
            calls = read_sample_table(args.outdir, sample, clf, "calls", columns=["read_id", "status", "classification"])
            if calls is None:
                continue
            fate_by_read = fates(calls)
            unknown = (~fate_by_read.index.isin(truth["read_id"])).sum()
            if unknown:
                print(f"{sample} {clf}: {unknown} reads in the calls are not in the truth (ignored)")
            for row in score(truth, fate_by_read, ["truth"]):
                rows.append({"sample": sample, "method": clf, "level": "class", "source": "", **row})
            if args.by_source:
                for row in score(truth, fate_by_read, ["truth", "source"]):
                    rows.append({"sample": sample, "method": clf, "level": "source", **row})
    if not rows:
        raise SystemExit("no calls tables found")
    out = pd.DataFrame(rows)
    os.makedirs(args.results, exist_ok=True)
    path = os.path.join(args.results, "truth_scores.tsv")
    out.to_csv(path, sep="\t", index=False)
    show = out[out["level"] == "class"][["sample", "method", "truth", "n_reads", "n_kept", "prop_kept", "prop_kept_lo",
                                         "prop_kept_hi", "n_removed", "n_unclassified", "n_filtered", "n_missing"]]
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(show.to_string(index=False))
    print(f"wrote {path} (human: prop_kept is the leakage; microbial: prop_kept is the recall)")


if __name__ == "__main__":
    main()
