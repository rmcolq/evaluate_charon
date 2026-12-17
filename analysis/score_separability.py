#!/usr/bin/env python3
"""How well does each per-read score separate human from microbial, on one dataset with truth?

The companion to plot_ed_sweep_comparison.py, which ranks the same scores as *dials* -- cost on
one dataset, benefit on another. This asks the cleaner question on a single dataset: given truth
for every read, how separable are the classes by each score on its own?

It needs charon.out rather than the leak tables, because the leak tables hold only released reads
and the question is about all of them, including the ones Charon held back.

Two measures, because they disagree and the disagreement is the point:

  AUC            bulk separability. On Hall artificial every score exceeds 0.999, so the bulk task
                 is nearly trivial and AUC cannot rank the scores at all.
  tail leakage   human reads above the threshold that retains a given fraction of true microbial
                 reads. This is the quantity the paper cares about, and here the scores differ by
                 more than an order of magnitude.

Note that "signed confidence" here is confidence multiplied by the call, which is NOT Charon's
decision rule: the rule also applies the unique-proportion criteria directly. Treat it as the
score in isolation, not as the classifier.
"""
import argparse
import sys, os
import numpy as np, pandas as pd

def parse(path):
    rid, call, conf, hu, mu, hp, mp, hpr, mpr = [], [], [], [], [], [], [], [], []
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[0] == "F":
                continue                      # F = removed by the length/quality filter, unscored
            sc = p[8]
            if "microbial:" not in sc or "human:" not in sc:
                continue
            d = {}
            for part in sc.strip().split(" "):
                if not part: continue
                f = part.split(":")
                if len(f) == 5:
                    d[f[0]] = (float(f[2]), float(f[3]), float(f[4]))   # prop, unique_prop, p
            if "microbial" not in d or "human" not in d:
                continue
            rid.append(p[1]); call.append(p[2]); conf.append(float(p[6]))
            mpr.append(d["microbial"][0]); mu.append(d["microbial"][1]); mp.append(d["microbial"][2])
            hpr.append(d["human"][0]);     hu.append(d["human"][1]);     hp.append(d["human"][2])
    return pd.DataFrame(dict(read_id=rid, call=call, confidence=conf,
                             human_unique_prop=hu, microbial_unique_prop=mu,
                             human_p=hp, microbial_p=mp,
                             human_prop=hpr, microbial_prop=mpr))

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--charon_out", required=True, help="charon.out for the dataset: every read, scored")
ap.add_argument("--truth", required=True, help="read2truth tsv")
ap.add_argument("--human_label", default="human")
ap.add_argument("--retain", nargs="+", type=float, default=[0.99, 0.995, 0.999],
                help="fractions of true microbial reads to retain, for the tail measure")
A = ap.parse_args()
OUT, TRUTH = A.charon_out, A.truth

D = parse(OUT)
t = pd.read_csv(TRUTH, sep="\t", header=None, names=["read_id", "label"], dtype=str)
D = D.merge(t, on="read_id", how="inner")
D["is_human"] = (D.label == A.human_label).astype(int)
print(f"{len(D):,} scored reads joined to truth; {D.is_human.sum():,} human")

def auc(score, y):
    """Mann-Whitney AUC: P(score higher for a human read than a non-human one)."""
    s = pd.Series(score).astype(float)
    ok = s.notna()
    s, yy = s[ok], pd.Series(y)[ok.values]
    r = s.rank()
    n1, n0 = int(yy.sum()), int((1 - yy).sum())
    if n1 == 0 or n0 == 0: return np.nan
    return (r[yy.values == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

y = D.is_human.values
signed_conf = np.where(D.call.values == "human", D.confidence.values, -D.confidence.values)
cands = {
    "signed confidence (call x confidence)": signed_conf,
    "human_unique_prop - microbial_unique_prop": D.human_unique_prop - D.microbial_unique_prop,
    "human_prop - microbial_prop (non-unique)": D.human_prop - D.microbial_prop,
    "human_unique_prop alone": D.human_unique_prop,
    "microbial_unique_prop alone (inverted)": -D.microbial_unique_prop,
    "p_human": D.human_p,
    "p_human - p_microbial": D.human_p - D.microbial_p,
}
print(f"\n{'score':<44}{'AUC':>8}")
res = {}
for k, v in cands.items():
    a = auc(v, y); res[k] = a
    print(f"  {k:<42}{a:>8.4f}")

print("\n--- tail: human reads above the threshold that retains N% of true microbial ---")
yb = D.is_human.values.astype(bool)
tail = {
    "signed confidence": -signed_conf,
    "microbial_up - human_up": (D.microbial_unique_prop - D.human_unique_prop).values,
    "microbial_prop - human_prop": (D.microbial_prop - D.human_prop).values,
    "microbial_unique_prop alone": D.microbial_unique_prop.values,
    "human_unique_prop alone (inverted)": -D.human_unique_prop.values,
    "p_microbial - p_human": (D.microbial_p - D.human_p).values,
}
hdr = "".join(f"{f'@ {r*100:g}% kept':>18}" for r in A.retain)
print(f"  {'score (higher = release)':<36}{hdr}")
for name, sc in tail.items():
    cells = []
    for r in A.retain:
        thr = np.quantile(sc[~yb], 1 - r)
        n = int((sc[yb] >= thr).sum())
        cells.append(f"{n:,} ({n/yb.sum()*100:.3f}%)".rjust(18))
    print(f"  {name:<36}" + "".join(cells))
print(f"\n  ({yb.sum():,} human reads in truth; AUC above is bulk separability, which saturates)")
