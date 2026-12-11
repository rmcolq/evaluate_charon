#!/usr/bin/env python3
"""Charon's per-read scores against the five categories, Charon's uncalled reads, and leaks at matched microbial
recall (paper Fig. 2; branch paper-scores-analysis, items 1-3 and 9).

Charon calls each read human, microbial or uncalled (U), or filters it (F). Only microbial calls are released;
uncalled reads are held back. A read is uncalled either by the low-complexity guard (compression and microbial-unique
share both low) or because its confidence is below the calling threshold (uncalled_reason, from the pipeline or
recomputed here with --guard_compression, --guard_microbial_unique and --charon_confidence).

Inputs, per sample (column names and file kinds: SCORE_COLUMNS and FILES in paper_common.py):
  <sample>_charon_scores   every Charon read (C, U, F) with its call, scores, uncalled_reason and confidence_band
                           (else the calls or leaks table of an older run, which may lack them)
  <sample>_<method>_leaks  every read each method kept, with mapping and BLAST (five_categories.py's input)
  <sample>_charon_uncalled every U read, mapped like the kept reads, uncalled_stratum (<band>_<reason>), and a seeded
                           BLAST sample per stratum (blast_sampled); <sample>_charon_uncalled_strata.csv gives each
                           stratum's population (n_reads: passing BLAST candidates)
  Hall: <sample>_<method>_calls and the read truth (--truth_tsv)

Outputs, in --results (pooled rows have sample = all or a group name, see --sample_groups / --first_group_size):

  scores_by_category.tsv          score distributions (n, median, quartiles, mean) per category, for Charon's kept
                                  reads and for the sampled uncalled reads (unweighted)          Fig. 2c left
  comparator_reads_charon_call.tsv for reads each comparator kept (passing the filter), by category: Charon's call
                                  (human, microbial, uncalled_guard, uncalled_low_confidence, filtered, missing),
                                  counts, fractions and median scores                           Fig. 2c right
  score_calibration.tsv           category fraction by confidence bin: Charon's kept reads (exact), the uncalled
                                  sample (weighted to the strata), and every read any method kept   Fig. 2c / ED
  uncalled_categories.tsv         five categories of the uncalled reads, extrapolated from the stratified sample per
                                  stratum, with intervals, split guard / low confidence / all   Result 2, ED
  hall_recall_curve.tsv           Hall: Charon's microbial recall (and human reads released) at each confidence
                                  threshold; the comparators' recall as points                  Fig. 2d x axis, 5a
  hprc_leak_curve.tsv             HPRC: Charon's released reads per category per million at each threshold
                                  (exact above the default threshold, plus the uncalled sample's estimate below it),
                                  and the comparators' as points                                Fig. 2d y axis
  matched_recall.tsv              per comparator and Hall sample: its recall, the strictest Charon threshold with at
                                  least that recall, and both methods' HPRC leaks there          Fig. 2d, ED table
  charon_scores_reads.tsv.gz      one row per read any method kept or in the uncalled sample, with Charon's call,
                                  scores and category, for plotting

Release rule at a threshold t (the default threshold is --charon_confidence): a read Charon called microbial is
released if its confidence >= t; below the default, a read uncalled for low confidence whose more probable side is
microbial (p_microbial > p_human, else microbial_prop > human_prop) is also released if t <= confidence < default.
The curves and the matched-recall table are given for two guard settings (column guard; --guard_settings): "held",
the guard keeps its reads at every threshold (only the confidence threshold moves, as in Charon), and "released",
the guard switched off, so a guard read whose more probable side is microbial is released when its confidence >= t,
at any t (at the default threshold too, so there "released" differs from Charon's own calls). With the filter applied (the
default; --no_filter disables it), reads failing --min_qual / --min_length are never released, as for every method.

  analysis/charon_scores.py --hprc_outdir out_hprc --hall_outdir out_hall --hall_samples artificial_ont \\
      simulated_ont --truth_tsv read2truth.ont.tsv --first_group_size 10 --results results/charon_scores
"""
import argparse
import os

import numpy as np
import pandas as pd

import five_categories as fc
import paper_common as pc

CALLS = ["human", "microbial", "uncalled_guard", "uncalled_low_confidence", "filtered", "missing"]
HEADLINE = {"possible_human": fc.LEAK_CATEGORIES, "confirmed_human": ["strong_human"]}
ASSESSED = fc.CATEGORIES[:-1]
UNCALLED_CONFIDENCE_EDGES = [2, 4, 7]       # conf0-2, conf2-4, conf4-7, conf7+ (the default threshold is 7)
CALIBRATION_EDGES = [2, 4, 7, 10, 15, 20, 30, 50]


# ---------------------------------------------------------------------------------------------------------------------
# Charon's scores

def charon_table(df, threshold=7.0, guard_compression=0.25, guard_microbial_unique=0.3, min_qual=7, min_length=140):
    """One row per read: read_id, charon_call (human, microbial, uncalled, filtered), uncalled_reason (guard,
    low_confidence; empty if called), guard_rule, below_threshold, side (the more probable side: microbial, human or
    ""), passes_filter, read_length, read_mean_q and the scores in SCORE_FIELDS."""
    status = pc.stext(df, "status")
    if pc.scol(df, "call"):         # C1's scores table: human, microbial, unclassified, filtered
        given = pc.stext(df, "call").replace({"unclassified": "uncalled", "non_host": "microbial", "host": "human"})
        call = given.where(given.isin(["human", "microbial", "uncalled", "filtered"]), "uncalled").astype(object)
    else:
        cls = pc.stext(df, "classification").replace({"non_host": "microbial", "host": "human"})
        call = pd.Series("uncalled", index=df.index, dtype=object)
        call[(status == "C") & (cls == "human")] = "human"
        call[(status == "C") & (cls == "microbial")] = "microbial"
    call[status == "F"] = "filtered"
    out = pd.DataFrame({"read_id": pc.strip_ids(df[pc.SCORE_COLUMNS["read_id"]]), "charon_call": call})
    for f in pc.SCORE_FIELDS:
        out[f] = pc.snum(df, f).values
    out["guard_rule"] = ((out["compression"] < guard_compression)
                         & (out["microbial_unique_prop"] < guard_microbial_unique)).values
    out["below_threshold"] = (out["confidence"] < threshold).values
    given = pc.stext(df, "uncalled_reason").str.strip().str.lower().values
    computed = np.where(out["guard_rule"], "guard", "low_confidence")
    reason = np.where(given != "", given, computed)
    out["uncalled_reason"] = np.where(call.values == "uncalled", reason, "")
    out["uncalled_reason_recomputed"] = pc.scol(df, "uncalled_reason") is None
    pm, ph = out["p_microbial"], out["p_human"]
    qm, qh = out["microbial_prop"], out["human_prop"]
    side = np.where(pm > ph, "microbial", np.where(ph > pm, "human",
                    np.where(qm > qh, "microbial", np.where(qh > qm, "human", ""))))
    side = np.where(call.values == "microbial", "microbial", np.where(call.values == "human", "human", side))
    out["side"] = side
    q, length = pc.snum(df, "read_mean_q"), pc.snum(df, "read_length")
    out["read_mean_q"], out["read_length"] = q.values, length.values
    if pc.scol(df, "passes_filter"):
        out["passes_filter"] = pc.sflag(df, "passes_filter").values
    else:
        out["passes_filter"] = ((q >= min_qual) & (length >= min_length)).values
    return out.drop_duplicates("read_id").reset_index(drop=True)


def call_with_reason(charon):
    """human, microbial, uncalled_guard, uncalled_low_confidence or filtered."""
    c = charon["charon_call"].astype(object).copy()
    unc = c == "uncalled"
    c[unc] = "uncalled_" + charon.loc[unc, "uncalled_reason"].replace("", "low_confidence")
    return c


GUARD_SETTINGS = {"held": False, "released": True}


def uncalled_released(charon, t, threshold, release_guard=False):
    """Uncalled reads released at threshold t: reads uncalled for low confidence whose more probable side is microbial,
    with t <= confidence < the default threshold (so none at or above the default); and, with release_guard (the
    guard switched off), guard reads whose more probable side is microbial with confidence >= t, at any t."""
    unc = charon["charon_call"].eq("uncalled") & charon["side"].eq("microbial")
    conf = charon["confidence"]
    rel = unc & charon["uncalled_reason"].eq("low_confidence") & (conf >= t) & (conf < threshold)
    if release_guard:
        rel |= unc & charon["uncalled_reason"].eq("guard") & (conf >= t)
    return rel.eq(True)


def released_at(charon, t, threshold, release_guard=False, apply_filter=True):
    """Whether each read is released at threshold t: called microbial with confidence >= t, or uncalled_released."""
    conf = charon["confidence"]
    rel = charon["charon_call"].eq("microbial") & (conf.isna() | (conf >= t))
    rel |= uncalled_released(charon, t, threshold, release_guard)
    if apply_filter:
        rel &= charon["passes_filter"]
    return rel


def uncalled_stratum(table, edges=UNCALLED_CONFIDENCE_EDGES):
    """<confidence_band>_<uncalled_reason>, as the pipeline's uncalled_stratum (conf0-2_low_confidence), for tables
    without it; the band is conf<lo>-<hi> / conf<last>+ from edges (the pipeline's --uncalled_confidence_edges)."""
    return pc.band(table["confidence"], edges, "conf") + "_" + table["uncalled_reason"].replace("", "low_confidence")


# ---------------------------------------------------------------------------------------------------------------------
# The uncalled reads: stratified BLAST sample (item 3)

def uncalled_context(unc_raw, charon, strata_counts=None, edges=UNCALLED_CONFIDENCE_EDGES, params=None):
    """The uncalled reads of one sample, ready for estimation. unc_raw: the pipeline's <sample>_charon_uncalled
    table (every U read, mapped, with the seeded BLAST sample marked by blast_sampled), or None.

    Only U reads passing the filter count. They split three ways, per stratum (uncalled_stratum, else computed):
      nonhuman   mapping only to a non-human contig: strong non-human without BLAST, counted exactly
      population BLAST candidates (a human or "both" alignment; unmapped too when unmapped reads were BLASTed): the
                 sampled, assessed ones are scaled to n_reads of <sample>_charon_uncalled_strata.csv (else to the
                 candidates counted here)
      outside    the rest (unmapped reads when --blast_unmapped was off, reads not mapped): not estimated, counted
    Returns dict(sample, nonhuman, populations, outside, reasons, n_sampled, reads), or None without a table."""
    if unc_raw is None or unc_raw.empty:
        return None
    df = fc.assign_categories(unc_raw, **(params or pc.CATEGORY_PARAMS))
    df["read_id"] = pc.strip_ids(df["read_id"])
    df["unc_sampled"] = pc.sflag(unc_raw, "uncalled_sampled").values
    own = pc.stext(unc_raw, "uncalled_stratum").replace({"nan": "", "None": ""}).values
    scores = charon.set_index("read_id")
    joined = scores.reindex(df["read_id"])
    for c in pc.SCORE_FIELDS + ["charon_call", "uncalled_reason", "side"]:
        df[c] = joined[c].values
    if pc.scol(unc_raw, "passes_filter"):
        passes = pc.sflag(unc_raw, "passes_filter").values
    else:
        passes = joined["passes_filter"].ne(False).values
    df = df[passes].copy()
    own = own[passes]
    df["stratum"] = np.where(own != "", own, uncalled_stratum(df, edges).values)
    state = df["map_state"]
    unmapped_searched = bool((state.eq("unmapped") & (fc.flag(df, "blast_searched") | df["unc_sampled"])).any())
    candidate = state.isin(["human_good", "human_weak", "both"]) | (state.eq("unmapped") & unmapped_searched)
    nonhuman = state.eq("non_human")
    outside = ~candidate & ~nonhuman
    if strata_counts is not None:
        pops = {str(k): int(v) for k, v in strata_counts.items()}
    else:
        pops = df[candidate].groupby("stratum").size().to_dict()
    reasons = {}
    for st in set(pops) | set(df["stratum"]):
        r = df.loc[df["stratum"] == st, "uncalled_reason"]
        r = r[r.fillna("") != ""]
        reasons[st] = r.iloc[0] if len(r) else ("guard" if "guard" in str(st) else "low_confidence")
    smp = df[df["unc_sampled"] & candidate & df["category"].ne("not_assessed")].copy()
    return {"sample": smp, "nonhuman": df[nonhuman].copy(), "populations": pops,
            "outside": df[outside].groupby("stratum").size().to_dict(), "reasons": reasons,
            "n_sampled": int(df["unc_sampled"].sum()), "reads": df}


def _masks(frame, extra=None):
    m = {c: frame["category"].eq(c) for c in ASSESSED}
    for name, cats in HEADLINE.items():
        m[name] = frame["category"].isin(cats)
    if extra is not None:
        m = {k: v & extra for k, v in m.items()}
    return m


def _exact(frame):
    return {k: int(v.sum()) for k, v in _masks(frame).items()}


def uncalled_estimates(ctx, sample, n_input_reads):
    """Rows of uncalled_categories.tsv for one sample: per stratum, then per reason (guard, low_confidence) and all."""
    rows = []
    if ctx is None:
        return rows
    smp, nh, pops, reasons = ctx["sample"], ctx["nonhuman"], ctx["populations"], ctx["reasons"]
    for stratum in sorted(pops):
        sub = smp[smp["stratum"] == stratum]
        est = pc.stratified_estimate(sub, {stratum: pops[stratum]}, _masks(sub),
                                     _exact(nh[nh["stratum"] == stratum]))
        for name, e in est.items():
            rows.append({"sample": sample, "level": "stratum", "stratum": stratum, "uncalled_reason": reasons[stratum],
                         "category": name, "population": pops[stratum] + int((nh["stratum"] == stratum).sum()),
                         "not_in_blast_population": int(ctx["outside"].get(stratum, 0)),
                         "n_sampled_assessed": len(sub), **e})
    for reason in ["guard", "low_confidence", "all"]:
        keep = [s for s in pops if reason == "all" or reasons.get(s) == reason]
        sub = smp[smp["stratum"].isin(keep)]
        nsub = nh[nh["stratum"].isin(keep)]
        est = pc.stratified_estimate(sub, {s: pops[s] for s in keep}, _masks(sub), _exact(nsub))
        for name, e in est.items():
            rows.append({"sample": sample, "level": "reason", "stratum": "all", "uncalled_reason": reason,
                         "category": name, "population": sum(pops[s] for s in keep) + len(nsub),
                         "not_in_blast_population": sum(n for s, n in ctx["outside"].items()
                                                        if reason == "all" or reasons.get(s) == reason),
                         "n_sampled_assessed": len(sub), **e})
    for r in rows:
        r["n_input_reads"] = n_input_reads
        for k in ("estimate", "lo", "hi"):
            r[f"{k}_per_million"] = r[k] / n_input_reads * 1e6 if n_input_reads else np.nan
    return rows


def pool_estimates(rows, groups, keys):
    """Sum estimates and bounds over samples, per group (all and each group)."""
    if not rows:
        return []
    df = pd.DataFrame(rows)
    out = []
    for gname, g in pc.group_views(df, groups):
        if g.empty:
            continue
        for key, h in g.groupby(keys, sort=False):
            key = key if isinstance(key, tuple) else (key,)
            row = dict(zip(keys, key))
            row["sample"] = gname
            row["n_samples"] = h["sample"].nunique()
            for c in ["population", "not_in_blast_population", "n_sampled_assessed", "estimate", "lo", "hi",
                      "unestimated", "n_input_reads"]:
                if c in h:
                    row[c] = h[c].sum()
            n = row.get("n_input_reads")
            for k in ("estimate", "lo", "hi"):
                row[f"{k}_per_million"] = row[k] / n * 1e6 if n else np.nan
            out.append(row)
    return out


# ---------------------------------------------------------------------------------------------------------------------
# Scores against categories (item 1)

def describe(values):
    v = pd.to_numeric(values, errors="coerce").dropna()
    if v.empty:
        return {"n": 0, "median": np.nan, "q25": np.nan, "q75": np.nan, "mean": np.nan, "min": np.nan, "max": np.nan}
    return {"n": len(v), "median": v.median(), "q25": v.quantile(0.25), "q75": v.quantile(0.75), "mean": v.mean(),
            "min": v.min(), "max": v.max()}


def scores_by_category(frames, groups):
    """frames: {population: DataFrame with sample, category and SCORE_FIELDS}. Long table: per sample (and pooled),
    population, category (and possible/confirmed human), score."""
    rows = []
    for population, df in frames.items():
        if df is None or df.empty:
            continue
        per_sample = [(s, g) for s, g in df.groupby("sample")]
        for sample, s in per_sample + pc.group_views(df, groups):
            cats = [(c, s[s["category"] == c]) for c in fc.CATEGORIES] + \
                   [(name, s[s["category"].isin(cats)]) for name, cats in HEADLINE.items()]
            for cat, g in cats:
                for f in pc.SCORE_FIELDS:
                    rows.append({"sample": sample, "population": population, "category": cat, "score": f,
                                 **describe(g[f])})
    return pd.DataFrame(rows)


def comparator_calls(leaked, groups):
    """leaked: reads comparators kept (passing filter), columns sample, method, category, charon_call_reason and
    scores. Counts of Charon's call per method x category, with fractions and median scores."""
    rows = []
    if leaked.empty:
        return pd.DataFrame(rows)
    views = [(s, g) for s, g in leaked.groupby("sample")] + pc.group_views(leaked, groups)
    for sample, s in views:
        for method, m in s.groupby("method", sort=False):
            cats = [(c, m[m["category"] == c]) for c in fc.CATEGORIES] + \
                   [(name, m[m["category"].isin(cats)]) for name, cats in HEADLINE.items()]
            for cat, g in cats:
                total = len(g)
                for call in CALLS:
                    h = g[g["charon_call_reason"] == call]
                    lo, hi = fc.wilson(len(h), total) if total else (np.nan, np.nan)
                    row = {"sample": sample, "method": method, "category": cat, "charon_call": call,
                           "n_reads": len(h), "n_category": total, "fraction": len(h) / total if total else np.nan,
                           "fraction_lo": lo, "fraction_hi": hi}
                    for f in ["confidence", "p_microbial", "microbial_unique_prop", "human_unique_prop"]:
                        v = pd.to_numeric(h[f], errors="coerce").dropna()
                        row[f"median_{f}"] = v.median() if len(v) else np.nan
                    rows.append(row)
    return pd.DataFrame(rows)


def calibration(kept, unc_contexts, union, edges, groups):
    """Category fraction by confidence bin. kept: Charon's kept passing reads (sample, category, confidence);
    unc_contexts: {sample: uncalled_context}; union: one row per read kept by any method (passing), with Charon's
    confidence. For the uncalled sample the fractions are weighted by stratum (population / sampled)."""
    rows = []

    def emit(population, sample, frame, weight=None):
        if frame.empty:
            return
        b = pc.band(frame["confidence"], edges, "conf")
        w = weight if weight is not None else pd.Series(1.0, index=frame.index)
        for bin_name in pc.band_order(edges, "conf") + ["na"]:
            in_bin = b == bin_name
            n_raw = int(in_bin.sum())
            if not n_raw:
                continue
            total = float(w[in_bin].sum())
            for name, mask in _masks(frame).items():
                k_raw = int((mask & in_bin).sum())
                k = float(w[mask & in_bin].sum())
                lo, hi = fc.wilson(k_raw, n_raw)
                rows.append({"sample": sample, "population": population, "confidence_bin": bin_name,
                             "category": name, "n_reads": k_raw, "n_bin": n_raw, "weighted_reads": k,
                             "weighted_bin": total, "fraction": k / total if total else np.nan,
                             "fraction_lo_unweighted": lo, "fraction_hi_unweighted": hi})

    frames = {"charon_kept": kept, "any_method_kept": union}
    for population, df in frames.items():
        if df is None or df.empty:
            continue
        df = df[df["category"] != "not_assessed"]
        for sample, g in pc.group_views(df, groups):
            emit(population, sample, g)
    unc = []
    for sample, ctx in unc_contexts.items():
        if ctx is None or ctx["sample"].empty:
            continue
        s = ctx["sample"].copy()
        n = s.groupby("stratum").size()
        s["weight"] = [ctx["populations"].get(st, 0) / n[st] for st in s["stratum"]]
        s["sample"] = sample
        unc.append(s)
    if unc:
        unc = pd.concat(unc, ignore_index=True)
        for sample, g in pc.group_views(unc, groups):
            emit("charon_uncalled_weighted", sample, g, g["weight"])
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------------------
# Leaks at matched microbial recall (item 2)

def hall_curve(charon, truth, thresholds, threshold, release_guard=False, apply_filter=True):
    """Charon's microbial recall and human reads released on a Hall sample at each threshold. truth: read_id ->
    human/microbial, restricted to the sample's reads; reads missing from Charon's table are never released."""
    t = charon.set_index("read_id").reindex(truth.index)
    t["charon_call"] = t["charon_call"].fillna("missing")
    t["passes_filter"] = t["passes_filter"].eq(True)
    t["uncalled_reason"] = t["uncalled_reason"].fillna("")
    t["side"] = t["side"].fillna("")
    micro = (truth == "microbial").values
    human = (truth == "human").values
    n_micro, n_human = int(micro.sum()), int(human.sum())
    rows = []
    for thr in thresholds:
        rel = released_at(t, thr, threshold, release_guard, apply_filter).values
        k = int((rel & micro).sum())
        kh = int((rel & human).sum())
        lo, hi = fc.wilson(k, n_micro)
        rows.append({"threshold": thr, "is_default": thr == threshold, "n_microbial": n_micro,
                     "microbial_released": k, "recall": k / n_micro if n_micro else np.nan, "recall_lo": lo,
                     "recall_hi": hi, "n_human": n_human, "human_released": kh,
                     "human_released_fraction": kh / n_human if n_human else np.nan})
    return rows


def comparator_recall(calls, truth, apply_filter=True, min_qual=7, min_length=140):
    """A comparator's microbial recall on a Hall sample: truth-microbial reads it kept (and passing the filter)."""
    fate = fc.fates(calls).reindex(truth.index).fillna("missing")
    kept = fate.eq("kept")
    if apply_filter:
        if fc.has(calls, "passes_filter"):
            passes = pd.Series(fc.flag(calls, "passes_filter").values, index=pc.strip_ids(calls["read_id"]))
        else:
            passes = pd.Series(((fc.num(calls, "read_mean_q") >= min_qual)
                                & (fc.num(calls, "read_length") >= min_length)).values,
                               index=pc.strip_ids(calls["read_id"]))
        passes = passes[~passes.index.duplicated()]
        kept &= passes.reindex(truth.index).eq(True)
    micro = truth.eq("microbial")
    human = truth.eq("human")
    k, n = int((kept & micro).sum()), int(micro.sum())
    lo, hi = fc.wilson(k, n)
    return {"n_microbial": n, "microbial_released": k, "recall": k / n if n else np.nan, "recall_lo": lo,
            "recall_hi": hi, "n_human": int(human.sum()), "human_released": int((kept & human).sum())}


def hprc_curve_sample(kept, ctx, thresholds, threshold, release_guard=False):
    """Charon's released reads per category on one HPRC sample at each threshold. kept: Charon's kept passing reads
    with category and confidence; ctx: uncalled_context (None: no estimate below the default threshold)."""
    rows = []
    for thr in thresholds:
        conf = kept["confidence"]
        rel = kept[conf.isna() | (conf >= thr)]
        exact = {k: int(v.sum()) for k, v in _masks(rel).items()}
        exact["not_assessed"] = int(rel["category"].eq("not_assessed").sum())
        est = {k: {"estimate": 0.0, "lo": 0.0, "hi": 0.0, "unestimated": 0.0} for k in exact}
        estimated = thr < threshold or release_guard     # uncalled reads can be released
        if estimated and ctx is not None:
            def relmask(frame):
                return uncalled_released(frame, thr, threshold, release_guard)
            smp, nh = ctx["sample"], ctx["nonhuman"]
            masks = _masks(smp, relmask(smp)) if len(smp) else {k: pd.Series(dtype=bool) for k in exact}
            nh_rel = nh[relmask(nh)] if len(nh) else nh
            e = pc.stratified_estimate(smp, ctx["populations"], masks, _exact(nh_rel) if len(nh_rel) else None)
            for k, v in e.items():
                est[k] = v
        for k in exact:
            e = est[k]
            rows.append({"threshold": thr, "is_default": thr == threshold, "category": k,
                         "exact": exact[k], "uncalled_estimate": e["estimate"] if estimated else 0.0,
                         "estimate": exact[k] + (e["estimate"] if estimated else 0.0),
                         "lo": exact[k] + (e["lo"] if estimated else 0.0),
                         "hi": exact[k] + (e["hi"] if estimated else 0.0),
                         "uncalled_estimated": bool(estimated and ctx is not None),
                         "unestimated_reads": e.get("unestimated", 0.0) if estimated else 0.0})
    return rows


def pool_curve(per_sample, groups, n_input):
    """Sum per-sample curve rows over samples, per group, as per million input reads."""
    if per_sample.empty:
        return per_sample
    out = []
    for gname, g in pc.group_views(per_sample, groups):
        if g.empty:
            continue
        n = sum(n_input.get(s, 0) for s in g["sample"].unique())
        for (guard, thr, cat), h in g.groupby(["guard", "threshold", "category"], sort=False):
            row = {"sample": gname, "n_samples": h["sample"].nunique(), "guard": guard, "threshold": thr,
                   "is_default": bool(h["is_default"].iloc[0]), "category": cat, "n_input_reads": n,
                   "uncalled_estimated": bool(h["uncalled_estimated"].all())}
            for c in ["exact", "uncalled_estimate", "estimate", "lo", "hi", "unestimated_reads"]:
                row[c] = h[c].sum()
            for c in ["estimate", "lo", "hi"]:
                row[f"{c}_per_million"] = row[c] / n * 1e6 if n else np.nan
            out.append(row)
    return pd.DataFrame(out)


def comparator_leaks(per_sample_counts, groups):
    """A comparator's HPRC leaks per group: possible and confirmed human (and each category) per million, with Wilson
    intervals, from five_categories.count_categories rows."""
    df = pd.DataFrame(per_sample_counts)
    out = []
    if df.empty:
        return df
    for gname, g in pc.group_views(df, groups):
        for (method, cat), h in g.groupby(["method", "category"], sort=False):
            k, n = h["n_reads"].sum(), h["n_input_reads"].sum()
            lo, hi = fc.wilson(k, n)
            out.append({"sample": gname, "method": method, "category": cat, "n_samples": h["sample"].nunique(),
                        "n_reads": int(k), "n_input_reads": n, "per_million": k / n * 1e6 if n else np.nan,
                        "per_million_lo": lo * 1e6, "per_million_hi": hi * 1e6})
    return pd.DataFrame(out)


def matched_threshold(curve, recall):
    """The strictest threshold whose recall is at least the comparator's; (threshold, matched). When no threshold
    reaches it, the loosest threshold, matched False."""
    ok = curve[curve["recall"] >= recall]
    if len(ok):
        return ok["threshold"].max(), True
    return curve["threshold"].min(), False


def matched_table(hall_curves, comp_recalls, hprc_curve, comp_leaks, threshold):
    """hall_curves: {hall_sample: DataFrame with a guard column}; comp_recalls: {(hall_sample, method): dict};
    hprc_curve: pooled curve (with guard); comp_leaks: comparator_leaks output. One row per Hall sample, comparator,
    guard setting (held: the guard keeps its reads at every threshold; released: the guard switched off) and HPRC
    group."""
    rows = []
    for (hall_sample, method), cr in comp_recalls.items():
        curves = hall_curves.get(hall_sample)
        if curves is None or curves.empty:
            continue
        for guard, curve in curves.groupby("guard", sort=False):
            t, ok = matched_threshold(curve, cr["recall"])
            at_t = curve[curve["threshold"] == t].iloc[0]
            at_default = curve[curve["is_default"]]
            hprc = hprc_curve[hprc_curve["guard"] == guard] if len(hprc_curve) else hprc_curve
            for gname in hprc["sample"].unique() if len(hprc) else []:
                row = {"hall_sample": hall_sample, "comparator": method, "guard": guard, "hprc_group": gname,
                       "comparator_recall": cr["recall"], "comparator_recall_lo": cr["recall_lo"],
                       "comparator_recall_hi": cr["recall_hi"], "matched_threshold": t, "matched": ok,
                       "charon_recall_at_matched": at_t["recall"],
                       "charon_recall_default": at_default["recall"].iloc[0] if len(at_default) else np.nan}
                for cat in ["possible_human", "confirmed_human"]:
                    c = comp_leaks[(comp_leaks["sample"] == gname) & (comp_leaks["method"] == method)
                                   & (comp_leaks["category"] == cat)] if len(comp_leaks) else comp_leaks
                    row[f"comparator_{cat}_per_million"] = c["per_million"].iloc[0] if len(c) else np.nan
                    row[f"comparator_{cat}_lo"] = c["per_million_lo"].iloc[0] if len(c) else np.nan
                    row[f"comparator_{cat}_hi"] = c["per_million_hi"].iloc[0] if len(c) else np.nan
                    for label, thr in (("matched", t), ("default", threshold)):
                        h = hprc[(hprc["sample"] == gname) & (hprc["threshold"] == thr) & (hprc["category"] == cat)]
                        row[f"charon_{label}_{cat}_per_million"] = \
                            h["estimate_per_million"].iloc[0] if len(h) else np.nan
                        row[f"charon_{label}_{cat}_lo"] = h["lo_per_million"].iloc[0] if len(h) else np.nan
                        row[f"charon_{label}_{cat}_hi"] = h["hi_per_million"].iloc[0] if len(h) else np.nan
                rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------------------

def load_charon(outdir, sample, method, args):
    raw = pc.load_kind(outdir, sample, method, pc.FILES["scores"])
    if raw is None:
        return None, None
    table = charon_table(raw, args.charon_confidence, args.guard_compression, args.guard_microbial_unique,
                         args.min_qual, args.min_length)
    missing = [f for f in pc.SCORE_FIELDS if table[f].isna().all()]
    return table, missing


def load_uncalled_strata(outdir, sample, method):
    path = os.path.join(outdir, sample, pc.FILES["uncalled_strata"].format(sample=sample, method=method))
    if not os.path.exists(path):
        return None
    s = pd.read_csv(path)
    return dict(zip(s["stratum"].astype(str), s["n_reads"]))


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hprc_outdir", help="pipeline output directory of the HPRC runs")
    ap.add_argument("--hprc_samples", nargs="+", help="default: every folder of --hprc_outdir (order sets the groups)")
    ap.add_argument("--hall_outdir", help="pipeline output directory of the Hall runs")
    ap.add_argument("--hall_samples", nargs="+", help="default: every folder of --hall_outdir")
    ap.add_argument("--truth_tsv", help="Hall read truth, read_id<TAB>label")
    ap.add_argument("--human_labels", nargs="+", default=["human"])
    ap.add_argument("--methods", nargs="+", default=pc.METHODS)
    ap.add_argument("--charon_method", default="charon")
    ap.add_argument("--results", default="results/charon_scores")
    ap.add_argument("--charon_confidence", type=float, default=pc.DEFAULTS["charon_confidence"],
                    help="Charon's calling threshold (--confidence) in the runs: the default release threshold")
    ap.add_argument("--guard_compression", type=float, default=pc.DEFAULTS["guard_compression"])
    ap.add_argument("--guard_microbial_unique", type=float, default=pc.DEFAULTS["guard_microbial_unique"])
    ap.add_argument("--guard_settings", nargs="+", choices=list(GUARD_SETTINGS), default=list(GUARD_SETTINGS),
                    help="curves and matched recall with the guard holding its reads at every threshold (held) and "
                         "with the guard switched off (released); default both")
    ap.add_argument("--thresholds", nargs="+", type=float, default=[float(x) for x in range(0, 51)],
                    help="confidence thresholds of the curve (default 0..50); the default threshold is added")
    ap.add_argument("--uncalled_confidence_bands", nargs="+", type=float, default=UNCALLED_CONFIDENCE_EDGES,
                    help="confidence band edges of the uncalled strata, used when the table has no uncalled_stratum")
    ap.add_argument("--calibration_bins", nargs="+", type=float, default=CALIBRATION_EDGES)
    ap.add_argument("--no_filter", action="store_true",
                    help="count reads failing --min_qual/--min_length as released on Hall (default: never released)")
    pc.add_group_args(ap)
    pc.add_category_args(ap)
    args = ap.parse_args(argv)
    if not args.hprc_outdir and not args.hall_outdir:
        ap.error("give --hprc_outdir, --hall_outdir or both")
    if args.hall_outdir and not args.truth_tsv:
        ap.error("--hall_outdir needs --truth_tsv")
    args.thresholds = sorted(set(args.thresholds) | {args.charon_confidence})
    return args


def run_hprc(args, groups, params, results):
    samples = args.hprc_samples or pc.discover_samples(args.hprc_outdir)
    comparators = [m for m in args.methods if m != args.charon_method]
    kept_all, unc_frames, leaked, union, unc_rows, curve_rows, comp_counts = [], [], [], [], [], [], []
    contexts, n_input, read_rows = {}, {}, []
    for sample in samples:
        charon, missing = load_charon(args.hprc_outdir, sample, args.charon_method, args)
        if charon is None:
            print(f"skip {sample}: no Charon table")
            continue
        if missing:
            print(f"{sample}: Charon's table lacks {', '.join(missing)} (the pipeline keeps scores for every read "
                  f"only from paper-scores-pipeline on)")
        calls = pc.load_kind(args.hprc_outdir, sample, args.charon_method, ("calls",))
        den = fc.load_denominators(args.hprc_outdir, sample, args.charon_method, calls)
        n_input[sample] = den["n_input_reads"] if den["n_input_reads"] == den["n_input_reads"] else len(charon)
        scores = charon.set_index("read_id")
        scores["charon_call_reason"] = call_with_reason(charon).values
        tables = {}
        for method in args.methods:
            df = pc.categorised_kept(args.hprc_outdir, sample, method, params)
            if df is None:
                continue
            df = df[df["passes_filter"]]
            tables[method] = df
            if method != args.charon_method:
                m_den = fc.load_denominators(args.hprc_outdir, sample, method,
                                             pc.load_kind(args.hprc_outdir, sample, method, ("calls",)))
                comp_counts += fc.count_categories(df, sample, method, m_den)
        # Charon's kept reads with its scores
        ck = tables.get(args.charon_method)
        if ck is not None:
            j = scores.reindex(ck["read_id"])
            k = pd.DataFrame({"sample": sample, "read_id": ck["read_id"].values, "category": ck["category"].values})
            for f in pc.SCORE_FIELDS:
                own = pd.to_numeric(ck[f], errors="coerce").values if f in ck.columns else np.nan
                k[f] = np.where(pd.notna(j[f].values), j[f].values, own)
            kept_all.append(k)
        # uncalled sample
        unc_raw = pc.load_kind(args.hprc_outdir, sample, args.charon_method, pc.FILES["uncalled"])
        ctx = uncalled_context(unc_raw, charon, load_uncalled_strata(args.hprc_outdir, sample, args.charon_method),
                               args.uncalled_confidence_bands, params)
        contexts[sample] = ctx
        unc_rows += uncalled_estimates(ctx, sample, n_input[sample])
        if ctx is not None and len(ctx["sample"]):
            u = ctx["sample"].assign(sample=sample)
            unc_frames.append(u[["sample", "read_id", "category", "stratum", "uncalled_reason"] + pc.SCORE_FIELDS])
        # comparators' kept reads: Charon's call and scores
        for method in comparators:
            df = tables.get(method)
            if df is None:
                continue
            j = scores.reindex(df["read_id"])
            f = pd.DataFrame({"sample": sample, "method": method, "read_id": df["read_id"].values,
                              "category": df["category"].values,
                              "charon_call_reason": j["charon_call_reason"].fillna("missing").values})
            for s in pc.SCORE_FIELDS:
                f[s] = j[s].values
            leaked.append(f)
        # every read any method kept (one row per read), with Charon's confidence
        reads = fc.read_level(tables) if tables else pd.DataFrame()
        if len(reads):
            u = pd.DataFrame({"sample": sample, "read_id": reads.index, "category": reads["category"].values})
            j = scores.reindex(reads.index)
            for s in pc.SCORE_FIELDS:
                u[s] = j[s].values
            u["charon_call"] = j["charon_call_reason"].fillna("missing").values
            id_sets = {m: set(t["read_id"]) for m, t in tables.items()}
            u["kept_by"] = ["+".join(m for m, ids in id_sets.items() if r in ids) for r in reads.index]
            union.append(u)
        # the curve
        if ck is not None:
            kc = kept_all[-1]
            for guard in args.guard_settings:
                for r in hprc_curve_sample(kc, ctx, args.thresholds, args.charon_confidence, GUARD_SETTINGS[guard]):
                    curve_rows.append({"sample": sample, "guard": guard, **r})
    cat = lambda xs: pd.concat(xs, ignore_index=True) if xs else pd.DataFrame()  # noqa: E731
    kept_all, unc_frames, leaked, union = cat(kept_all), cat(unc_frames), cat(leaked), cat(union)
    scores_by_category({"charon_kept": kept_all, "charon_uncalled_sampled": unc_frames}, groups) \
        .to_csv(os.path.join(results, "scores_by_category.tsv"), sep="\t", index=False)
    comparator_calls(leaked, groups).to_csv(os.path.join(results, "comparator_reads_charon_call.tsv"), sep="\t",
                                            index=False)
    calibration(kept_all, contexts, union, args.calibration_bins, groups) \
        .to_csv(os.path.join(results, "score_calibration.tsv"), sep="\t", index=False)
    unc = pd.DataFrame(unc_rows + pool_estimates([r for r in unc_rows if r["level"] == "reason"], groups,
                                                 ["level", "stratum", "uncalled_reason", "category"]))
    unc.to_csv(os.path.join(results, "uncalled_categories.tsv"), sep="\t", index=False)
    per_sample_curve = pd.DataFrame(curve_rows)
    pooled = pool_curve(per_sample_curve, groups, n_input)
    comp = comparator_leaks(comp_counts, groups)
    curve_out = pd.concat([per_sample_curve.assign(level="sample"), pooled.assign(level="pooled")], ignore_index=True)
    curve_out.to_csv(os.path.join(results, "hprc_leak_curve.tsv"), sep="\t", index=False)
    comp.to_csv(os.path.join(results, "hprc_comparator_leaks.tsv"), sep="\t", index=False)
    if len(union):
        union.to_csv(os.path.join(results, "charon_scores_reads.tsv.gz"), sep="\t", index=False)
    return pooled, comp


def run_hall(args, results):
    samples = args.hall_samples or pc.discover_samples(args.hall_outdir)
    truth_all = fc.load_truth(args.truth_tsv, set(args.human_labels))["truth"]
    curves, comp, rows = {}, {}, []
    for sample in samples:
        calls = {m: pc.load_kind(args.hall_outdir, sample, m, ("calls",)) for m in args.methods}
        ids = set()
        for c in calls.values():
            if c is not None:
                ids |= set(c["read_id"])
        charon, _ = load_charon(args.hall_outdir, sample, args.charon_method, args)
        if charon is not None:
            ids |= set(charon["read_id"])
        truth = truth_all[truth_all.index.isin(ids)]
        if truth.empty:
            print(f"skip Hall {sample}: no reads with truth")
            continue
        if charon is not None:
            c = pd.concat([pd.DataFrame(hall_curve(charon, truth, args.thresholds, args.charon_confidence,
                                                   GUARD_SETTINGS[g], not args.no_filter)).assign(guard=g)
                           for g in args.guard_settings], ignore_index=True)
            curves[sample] = c
            rows += [{"sample": sample, "method": args.charon_method, "kind": "curve", **r}
                     for r in c.to_dict("records")]
        for m, cdf in calls.items():
            if m == args.charon_method or cdf is None:
                continue
            r = comparator_recall(cdf, truth, not args.no_filter, args.min_qual, args.min_length)
            comp[(sample, m)] = r
            rows.append({"sample": sample, "method": m, "kind": "point", "guard": "", **r})
    pd.DataFrame(rows).to_csv(os.path.join(results, "hall_recall_curve.tsv"), sep="\t", index=False)
    return curves, comp


def main(argv=None):
    args = parse_args(argv)
    results = pc.ensure_dir(args.results)
    params = pc.category_params(args)
    fc._CUTOFFS.update(min_qual=args.min_qual, min_length=args.min_length)
    pooled = comp_leaks = None
    if args.hprc_outdir:
        samples = args.hprc_samples or pc.discover_samples(args.hprc_outdir)
        groups = pc.load_groups(args, samples)
        pooled, comp_leaks = run_hprc(args, groups, params, results)
    if args.hall_outdir:
        curves, comp = run_hall(args, results)
        if pooled is not None and len(pooled):
            matched_table(curves, comp, pooled, comp_leaks, args.charon_confidence) \
                .to_csv(os.path.join(results, "matched_recall.tsv"), sep="\t", index=False)
    print(f"wrote {results}")


if __name__ == "__main__":
    main()
