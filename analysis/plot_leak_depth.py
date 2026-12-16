#!/usr/bin/env python3
"""Depth of the released residue: can any single position be genotyped?

Result 4 closes two doors. This script answers the first ("depth"): does a method's residue ever
reach the per-base coverage needed to call a genotype at even one position? That is a deliberately
conservative criterion -- forensic identification needs tens of independent markers (Lin, Owen &
Altman 2004) -- and it needs no donor data at all, only the leak alignments, so it can be computed
without anything identifying leaving the sequencing site.

The second door ("breadth", whether many 1x observations can be aggregated) is the likelihood-ratio
analysis and is not computed here.

For each sample, method and quality floor it reports the maximum per-base depth of the possible-human
leaks, where that maximum falls, and how much of it is mitochondrial. The mitochondrion is called out
because a host index that omits or under-represents chrM releases mitochondrial reads at depth, and
mitochondrial sequence is unambiguously human and routinely used to type a maternal lineage.

  analysis/plot_leak_depth.py --outdir results/ont --manifest manifests/human_nanopore.csv \
      -o leak_depth.png --table leak_depth.tsv
"""
import argparse
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_common as pc
from chemistry_groups import chemistry_groups, ordered

POSSIBLE_HUMAN = ["strong_human", "weak_human", "cannot_exclude"]
MITO = {"chrm", "mt", "m", "chrmt", "chrm_ref"}
MITO_BP = 16569  # rCRS / CHM13 chrM length, for the whole-mitogenome coverage estimate

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--outdir", required=True, help="evaluation run directory for one read type (per-sample tables)")
ap.add_argument("--manifest", default="manifests/human_nanopore.csv", help="gives each sample's chemistry group")
ap.add_argument("--samples", nargs="+", default=None, help="default: every sample found in --outdir")
ap.add_argument("--methods", nargs="+", default=["charon", "deacon", "nohuman"])
ap.add_argument("--min_q", type=float, nargs="+", default=[7.0, 10.0],
                help="quality floors to report; the first is the permissive comparison, the last the fair one")
ap.add_argument("--min_length", type=float, default=140.0)
ap.add_argument("--genotype_depth", type=float, default=5.0,
                help="per-base depth marked as sufficient to call a genotype at a position")
ap.add_argument("-o", "--output", default="leak_depth.png")
ap.add_argument("--table", default="leak_depth.tsv")
args = ap.parse_args()

B = args.outdir
num = lambda d, c: pd.to_numeric(d[c], errors="coerce")


def intervals(d):
    """Alignment intervals of the leaks, dropping reads with no alignment."""
    d = d.dropna(subset=["ref_name", "ref_start"]).copy()
    if not len(d):
        return d
    d["s"] = num(d, "ref_start")
    d["e"] = num(d, "ref_end")
    d["e"] = d["e"].fillna(d["s"] + num(d, "read_length"))
    return d.dropna(subset=["s", "e"])


def depth_profile(d):
    """Max per-base depth by sweep line, where it falls, and bases at each depth."""
    if not len(d):
        return 0, None, {}
    best, where = 0, None
    bases = defaultdict(float)
    for ref, g in d.groupby("ref_name"):
        events = sorted([(r.s, 1) for r in g.itertuples()] + [(r.e, -1) for r in g.itertuples()])
        cur, prev = 0, None
        for pos, delta in events:
            if prev is not None and pos > prev and cur > 0:
                bases[cur] += pos - prev
            cur += delta
            prev = pos
            if cur > best:
                best, where = cur, (ref, pos)
    return best, where, dict(bases)


rows = []
samples = args.samples or [s for s in pc.discover_samples(B) if s != "ont"]
groups = chemistry_groups(args.manifest)
by_group = ordered(groups, samples)

for q in args.min_q:
    for group, members in by_group.items():
        for sample in members:
            for method in args.methods:
                try:
                    k = pc.categorised_kept(B, sample, method)
                except Exception as exc:
                    print(f"  skipping {sample}/{method}: {exc}", file=sys.stderr)
                    continue
                k = k[(pc.snum(k, "read_mean_q") >= q)
                      & (pc.snum(k, "read_length") >= args.min_length)
                      & k.category.isin(POSSIBLE_HUMAN)]
                iv = intervals(k)
                best, where, bases = depth_profile(iv)
                mito = iv[iv.ref_name.astype(str).str.lower().isin(MITO)] if len(iv) else iv
                mito_bp = num(mito, "read_length").sum() if len(mito) else 0.0
                deep = sum(v for d, v in bases.items() if d >= args.genotype_depth)
                rows.append(dict(
                    min_q=q, group=group, sample=sample, method=method,
                    n_leaks=len(k), n_aligned=len(iv),
                    max_depth=best,
                    deepest_locus=f"{where[0]}:{where[1]:.0f}" if where else "",
                    deepest_is_mito=bool(where) and str(where[0]).lower() in MITO,
                    bases_at_genotype_depth=deep,
                    n_mito_reads=len(mito), mito_bases=mito_bp,
                    mitogenome_coverage=mito_bp / MITO_BP,
                    genotypable=best >= args.genotype_depth,
                ))

T = pd.DataFrame(rows)
if not len(T):
    sys.exit("no samples found; check --outdir and --samples")
T.to_csv(args.table, sep="\t", index=False, float_format="%.3f")
print(f"wrote {args.table}  ({len(T)} rows)")

for q in args.min_q:
    sub = T[T.min_q == q]
    gt = sub[sub.genotypable]
    print(f"\nQ{q:g} / {args.min_length:g} bp: {len(gt)} of {len(sub)} sample-method residues reach "
          f"{args.genotype_depth:g}x at some position")
    for _, r in gt.sort_values("max_depth", ascending=False).iterrows():
        print(f"    {r['method']:<9}{r['sample']:<9}{r['group']:<9}{r['max_depth']:>4.0f}x at {r['deepest_locus']}"
              f"   mitogenome {r['mitogenome_coverage']:.1f}x")

# ---- figure: max per-base depth, one point per sample, a panel per quality floor
MARKERS = {"R10": "o", "R9 2021": "^", "R9 2022": "v", "R9 2023": "s"}
FLOOR = 0.5  # where a depth of 0 is drawn on the log axis
fig, axes = plt.subplots(1, len(args.min_q), figsize=(5.2 * len(args.min_q), 4.6), sharey=True)
axes = np.atleast_1d(axes)

for ax, q in zip(axes, args.min_q):
    sub = T[T.min_q == q]
    for xi, method in enumerate(args.methods):
        for group in by_group:
            d = sub[(sub.method == method) & (sub.group == group)]
            if not len(d):
                continue
            y = d.max_depth.replace(0, FLOOR).astype(float)
            x = xi + np.linspace(-0.18, 0.18, len(d)) if len(d) > 1 else [xi]
            ax.scatter(x, y, marker=MARKERS.get(group, "o"), s=58, zorder=3,
                       facecolor="none" if group == "R9 2022" else None,
                       edgecolor="black", linewidth=0.9)
            for xv, (_, r) in zip(np.atleast_1d(x), d.iterrows()):
                if r.deepest_is_mito and r.max_depth >= args.genotype_depth:
                    ax.annotate("chrM", (xv, r.max_depth), textcoords="offset points",
                                xytext=(7, -2), fontsize=8, color="firebrick")
    ax.axhline(args.genotype_depth, color="firebrick", linestyle="--", linewidth=1, zorder=1)
    ax.axhline(1, color="0.75", linestyle=":", linewidth=1, zorder=1)
    ax.set_yscale("log")
    ax.set_xticks(range(len(args.methods)))
    ax.set_xticklabels(args.methods)
    ax.set_title(f"Q{q:g} / {args.min_length:g} bp")
    ax.set_xlim(-0.6, len(args.methods) - 0.4)
    ax.grid(axis="y", alpha=0.25)

axes[0].set_ylabel("maximum per-base depth of the residue")
axes[-1].annotate(f"{args.genotype_depth:g}x: enough to genotype a position",
                  xy=(0.98, args.genotype_depth), xycoords=("axes fraction", "data"),
                  ha="right", va="bottom", fontsize=8, color="firebrick")
handles = [Line2D([], [], marker=MARKERS.get(g, "o"), linestyle="none", color="black",
                  markerfacecolor="none" if g == "R9 2022" else "black", label=g) for g in by_group]
axes[-1].legend(handles=handles, fontsize=8, frameon=False, loc="upper right",
                bbox_to_anchor=(1.0, 0.92))
fig.suptitle("Can the released residue genotype a single position?", y=0.99, fontsize=12)
fig.tight_layout()
fig.savefig(args.output, dpi=200)
print(f"wrote {args.output}")
