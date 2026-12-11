"""Sample groups and quality / length bands, shared by five_categories.py and the paper analysis scripts.

Groups (paper-scores-analysis item 9): the low-complexity guard was tuned on the first 10 HPRC samples, so the later
20 are the clean test. Every pooled output is given for all samples and for each group (--sample_groups TSV, or
--first_group_size N for the first N samples given against the rest).

Bands (item 4): quality and length bands, named as bin/blast_scope.py names its strata (q7-8, len140-500, q10+).
The edges are parameters, to be fixed after the Q7-Q10 exploration.
"""
import numpy as np
import pandas as pd

GROUP_ALL = "all"


def add_group_args(ap):
    g = ap.add_argument_group("sample groups (pooled outputs are given for each group and for all samples)")
    g.add_argument("--sample_groups", help="TSV sample<TAB>group, e.g. first_10 / later_20 (header optional)")
    g.add_argument("--first_group_size", type=int,
                   help="the first N samples of --samples form group first_<N>, the rest later_<M> (the guard was "
                        "tuned on the first 10 HPRC samples)")


def load_groups(args, samples):
    """{sample: group}; empty when no groups are given (then only "all" is reported)."""
    if getattr(args, "sample_groups", None):
        t = pd.read_csv(args.sample_groups, sep="\t", header=None, names=["sample", "group"], dtype=str)
        if t.iloc[0]["sample"] == "sample":
            t = t.iloc[1:]
        return dict(zip(t["sample"], t["group"]))
    n = getattr(args, "first_group_size", None)
    if n:
        samples = list(samples)
        first, later = samples[:n], samples[n:]
        out = {s: f"first_{len(first)}" for s in first}
        out.update({s: f"later_{len(later)}" for s in later})
        return out
    return {}


def group_views(df, groups, sample_col="sample"):
    """[(group, rows)]: all samples, then each group in order of first appearance (samples without a group are only
    in "all")."""
    views = [(GROUP_ALL, df)]
    if groups and len(df):
        g = df[sample_col].map(groups)
        for name in dict.fromkeys(groups.values()):
            views.append((name, df[g == name]))
    return views


# ---------------------------------------------------------------------------------------------------------------------
# Bands (C2 item 4)

QUALITY_EDGES = [7, 8, 9, 10]          # q0-7, q7-8, q8-9, q9-10, q10+ (set after the Q7-Q10 exploration)
LENGTH_EDGES = [70, 140, 500, 1000]    # len0-70, len70-140, len140-500, len500-1000, len1000+


def band(values, edges, prefix):
    """The band of each value, as bin/blast_scope.py names them: <prefix><lo>-<hi>, or <prefix><last>+; "na" when the
    value is missing."""
    edges = sorted(edges)
    v = pd.to_numeric(pd.Series(values), errors="coerce")
    labels = []
    lo = 0
    for e in edges:
        labels.append(f"{prefix}{lo:g}-{e:g}")
        lo = e
    labels.append(f"{prefix}{lo:g}+")
    idx = np.searchsorted(np.asarray(edges, dtype=float), v.fillna(0).to_numpy(), side="right")
    out = pd.Series(np.asarray(labels, dtype=object)[idx], index=v.index)
    return out.where(v.notna(), "na")


def band_order(edges, prefix):
    return list(band(pd.Series([-1.0] + [float(e) for e in sorted(edges)]), edges, prefix))


def add_bands(df, quality_edges=QUALITY_EDGES, length_edges=LENGTH_EDGES, quality_col="read_mean_q",
              length_col="read_length"):
    """quality_band and length_band columns (\"na\" where the value is missing)."""
    out = df.copy()
    q = pd.to_numeric(df[quality_col], errors="coerce") if quality_col in df.columns else pd.Series(np.nan, index=df.index)
    n = pd.to_numeric(df[length_col], errors="coerce") if length_col in df.columns else pd.Series(np.nan, index=df.index)
    out["quality_band"] = band(q, quality_edges, "q").values
    out["length_band"] = band(n, length_edges, "len").values
    return out
