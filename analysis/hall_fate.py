#!/usr/bin/env python3
"""Where Hall's true microbial reads go, per method (paper Fig. 5b; and the filter's cost per band, Fig. 4b).

Each read with truth is put in one fate per method:
  released      the method kept it (called microbial) and it passes the filter
  uncalled      Charon left it uncalled (held back, not released)
  filtered      it fails the evaluation filter (--min_qual / --min_length, the same for every method), or Charon
                filtered it (F)
  called_human  the method removed it as human
  missing       not in the method's output
Recall alone hides the uncalled set; this puts it in the same units. With --no_filter, a kept read failing the filter
is released and only Charon's own F is filtered.

Inputs: <outdir>/<sample>/<sample>_<method>_calls (read_id, status, classification, read_length, read_mean_q,
passes_filter) and the truth (--truth_tsv; --truth_curated_tsv as a second truth set).

Outputs, in --results:
  hall_fate.tsv          per sample, truth set, method, truth class (microbial, human) and fate: reads, fraction of
                         the class, 95% Wilson interval; band_type all
  hall_fate_by_band.tsv  the same per quality band and per length band (band_type quality / length): what the
                         filter costs in microbial reads in each band (Fig. 4b)

  analysis/hall_fate.py --outdir out_hall --samples artificial_ont simulated_ont --truth_tsv read2truth.ont.tsv \\
      --truth_curated_tsv read2truth.ont.curated.tsv --results results/hall_fate
"""
import argparse
import os

import numpy as np
import pandas as pd

import five_categories as fc
import paper_common as pc

FATES = ["released", "uncalled", "filtered", "called_human", "missing"]


def method_fates(calls, ids, apply_filter=True, min_qual=7, min_length=140):
    """Fate of each read in ids (an Index) for one method's calls table; also read_length and read_mean_q."""
    base = fc.fates(calls)          # kept, removed, unclassified, filtered
    fate = base.reindex(ids).map({"kept": "released", "removed": "called_human", "unclassified": "uncalled",
                                  "filtered": "filtered"}).fillna("missing")
    rid = pc.strip_ids(calls["read_id"])
    info = pd.DataFrame({"read_length": fc.num(calls, "read_length").values,
                         "read_mean_q": fc.num(calls, "read_mean_q").values}, index=rid)
    if fc.has(calls, "passes_filter"):
        info["passes_filter"] = fc.flag(calls, "passes_filter").values
    else:
        info["passes_filter"] = ((info["read_mean_q"] >= min_qual) & (info["read_length"] >= min_length)).values
    info = info[~info.index.duplicated()].reindex(ids)
    if apply_filter:
        fails = info["passes_filter"].eq(False) & fate.ne("missing")
        fate = fate.where(~fails, "filtered")
    return pd.DataFrame({"fate": fate.values, "read_length": info["read_length"].values,
                         "read_mean_q": info["read_mean_q"].values}, index=ids)


def fate_rows(fates, truth, keys, band_cols=None):
    """Counts per truth class and fate (and band). fates: DataFrame(fate, bands) indexed by read; truth: Series."""
    df = fates.assign(truth=truth.reindex(fates.index).values)
    rows = []
    views = [("all", "all", df)]
    for band_type, col in (band_cols or {}).items():
        for name, g in df.groupby(col, sort=False):
            views.append((band_type, name, g))
    for band_type, name, g in views:
        for cls in ["microbial", "human"]:
            c = g[g["truth"] == cls]
            n = len(c)
            for fate in FATES:
                k = int((c["fate"] == fate).sum())
                lo, hi = fc.wilson(k, n) if n else (np.nan, np.nan)
                rows.append({**keys, "band_type": band_type, "band": name, "truth_class": cls, "fate": fate,
                             "n_reads": k, "n_class": n, "fraction": k / n if n else np.nan, "lo": lo, "hi": hi})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=pc.METHODS)
    ap.add_argument("--truth_tsv", required=True)
    ap.add_argument("--truth_curated_tsv")
    ap.add_argument("--human_labels", nargs="+", default=["human"])
    ap.add_argument("--min_qual", type=float, default=7)
    ap.add_argument("--min_length", type=int, default=140)
    ap.add_argument("--no_filter", action="store_true")
    ap.add_argument("--quality_bands", nargs="+", type=float, default=pc.QUALITY_EDGES)
    ap.add_argument("--length_bands", nargs="+", type=float, default=pc.LENGTH_EDGES)
    ap.add_argument("--results", default="results/hall_fate")
    args = ap.parse_args(argv)
    results = pc.ensure_dir(args.results)
    truths = {"original": fc.load_truth(args.truth_tsv, set(args.human_labels))["truth"]}
    if args.truth_curated_tsv:
        truths["curated"] = fc.load_truth(args.truth_curated_tsv, set(args.human_labels))["truth"]
    rows, band_rows = [], []
    for sample in args.samples or pc.discover_samples(args.outdir):
        calls = {m: pc.load_kind(args.outdir, sample, m, ("calls",)) for m in args.methods}
        calls = {m: c for m, c in calls.items() if c is not None}
        if not calls:
            print(f"skip {sample}: no calls tables")
            continue
        ids = pd.Index(sorted(set().union(*(set(pc.strip_ids(c["read_id"])) for c in calls.values()))))
        for truth_set, truth in truths.items():
            t = truth.reindex(ids).dropna()
            for m, c in calls.items():
                f = method_fates(c, t.index, not args.no_filter, args.min_qual, args.min_length)
                f = pc.add_bands(f, args.quality_bands, args.length_bands)
                keys = {"sample": sample, "truth_set": truth_set, "method": m}
                rows += fate_rows(f, t, keys)
                band_rows += fate_rows(f, t, keys, {"quality": "quality_band", "length": "length_band"})
    pd.DataFrame(rows).to_csv(os.path.join(results, "hall_fate.tsv"), sep="\t", index=False)
    b = pd.DataFrame(band_rows)
    if len(b):
        b = b[b["band_type"] != "all"]
    b.to_csv(os.path.join(results, "hall_fate_by_band.tsv"), sep="\t", index=False)
    print(f"wrote {results}")


if __name__ == "__main__":
    main()
