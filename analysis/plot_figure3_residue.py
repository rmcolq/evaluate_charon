#!/usr/bin/env python3
"""Paper Figure 3, "Where the residue comes from": which human reads each method releases, and why.

  a  possible-human and strong-human reads released per sample, Q10 / 140 bp for every method, for
     Charon, deacon and nohuman; marker by chemistry group (R10; R9 2021; later R9 runs open).
  b  R10: mean quality of the released possible-human reads against the human reads Charon removed,
     with the Q10 line. The leaks sit at the quality floor (R10 was deposited unfiltered).
  c  R9 2021: read length, the same comparison, with the 140 bp line. The leaks sit at the length floor.
  d  per-sample table: possible / strong human at Q7 and at Q10, and possible-human leaks per million
     reads at Q10, with a total per chemistry group.

Chemistry groups come from the manifest (chemistry_groups.py), never from observed quality. Every
quality and length is Charon's, from its per-read report, which lists every input read and so serves
as the common denominator for all methods. Possible human = strong + weak + cannot exclude
(five_categories.py).

  analysis/plot_figure3_residue.py --outdir results/ont --manifest manifests/human_nanopore.csv -o figure3.png
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_common as pc
from chemistry_groups import chemistry_groups, ordered

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--outdir", required=True, help="evaluation run directory for one read type (per-sample tables)")
ap.add_argument("--manifest", default="manifests/human_nanopore.csv", help="gives each sample's chemistry group")
ap.add_argument("--samples", nargs="+", default=None, help="default: every sample found in --outdir")
ap.add_argument("--charon_out", default="{outdir}/ont/{sample}/{sample}_charon.out",
                help="Charon's per-read report; {outdir} and {sample} are filled in")
ap.add_argument("-o", "--output", default="figure3.png")
args = ap.parse_args()
B = args.outdir; OUT = args.output
samples = args.samples or [s for s in pc.discover_samples(B) if s != "ont"]
G = ordered(chemistry_groups(args.manifest), samples)
GCOL = {g: c for g, c in zip(G, ["#2c7fb8", "#d95f0e", "#fdae6b", "#a63603"])}
METH = ["charon", "deacon", "nohuman"]; LAB = {"charon": "Charon", "deacon": "deacon", "nohuman": "nohuman"}
PH = ["strong_human", "weak_human", "cannot_exclude"]

reads = []; counts = []
for g, S in G.items():
    for s in S:
        r = pd.read_csv(args.charon_out.format(outdir=B, sample=s), sep="\t", header=None,
                        usecols=[0, 1, 2, 3, 5], names=["st", "id", "cls", "L", "q"], dtype={"id": str})
        r["L"] = pd.to_numeric(r.L, errors="coerce"); r["q"] = pd.to_numeric(r.q, errors="coerce")
        r = r[(r.q >= 7) & (r.L >= 140)].copy(); r["group"] = g; r["sample"] = s
        r["charon_removed"] = (r.st == "C") & (r.cls == "human")
        for m in METH:
            k = pc.categorised_kept(B, s, m)
            ph = set(k.loc[k.category.isin(PH), "read_id"].astype(str))
            st = set(k.loc[k.category == "strong_human", "read_id"].astype(str))
            r[m] = r.id.isin(ph)
            kq = pc.snum(k, "read_mean_q"); kl = pc.snum(k, "read_length"); kk = k[(kq >= 10) & (kl >= 140)]
            k7 = k[(kq >= 7) & (kl >= 140)]
            counts.append(dict(group=g, sample=s, method=m, n10=int((r.q >= 10).sum()),
                               possible=int(kk.category.isin(PH).sum()), strong=int((kk.category == "strong_human").sum()),
                               possible7=int(k7.category.isin(PH).sum()), strong7=int((k7.category == "strong_human").sum())))
        reads.append(r[["group", "sample", "L", "q", "charon_removed"] + METH])
R = pd.concat(reads); C = pd.DataFrame(counts)

fig = plt.figure(figsize=(17, 11))
gs = fig.add_gridspec(2, 6, height_ratios=[1, 1.05], hspace=0.32, wspace=0.42)
def tag(ax, t): ax.text(-0.13, 1.06, t, transform=ax.transAxes, fontsize=15, fontweight="bold")
def clean(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---- a: per-sample counts at Q10
ax = fig.add_subplot(gs[0, 0:2]); tag(ax, "a"); clean(ax)
rng = np.random.default_rng(3); ZERO = 0.4
CC = {"strong": "#b2182b", "possible": "#6a1b9a"}
for i, m in enumerate(METH):
    for _, r in C[C.method == m].iterrows():
        for cls, off in (("strong", -0.17), ("possible", 0.17)):
            v = r[cls]; y = v if v > 0 else ZERO
            mk = "o" if r.group == "R10" else "^"; op = r.group not in ("R10", "R9 2021")
            ax.scatter(i + off + rng.uniform(-0.09, 0.09), y, s=34, marker=mk,
                       facecolor="white" if op else CC[cls], edgecolor=CC[cls] if op else "white", linewidth=1.1 if op else 0.6, zorder=3)
ax.set_yscale("log"); ax.set_ylim(0.28, 8000); ax.axhspan(0.28, 0.65, color="#f2f2f2", zorder=0)
ax.set_yticks([ZERO, 1, 10, 100, 1000]); ax.set_yticklabels(["0", "1", "10", "100", "1,000"]); ax.minorticks_off()
ax.set_xticks(range(3)); ax.set_xticklabels([LAB[m] for m in METH]); ax.set_xlim(-0.55, 2.55)
ax.set_ylabel("leaked reads per sample")
ax.set_title("Leaks per sample, Q10 / 140 bp for all", fontsize=10.5, loc="left")
ax.legend(handles=[Line2D([], [], marker="s", ls="", mfc=CC["strong"], mec="white", ms=7, label="strong human"),
                   Line2D([], [], marker="s", ls="", mfc=CC["possible"], mec="white", ms=7, label="possible human"),
                   Line2D([], [], marker="o", ls="", mfc="#888", mec="white", ms=6, label="R10"),
                   Line2D([], [], marker="^", ls="", mfc="#888", mec="white", ms=6, label="R9 2021"),
                   Line2D([], [], marker="^", ls="", mfc="white", mec="#888", ms=6, label="R9, later runs")],
          fontsize=7.5, frameon=False, ncol=2, loc="upper left")

# ---- c: R10 quality, leaks vs removed (Charon, deacon)
def dist(ax, d, col, edges, logx, cut, cutlab, title, xlabel):
    rem = d.loc[d.charon_removed, col]
    h, _ = np.histogram(rem, edges); ax.stairs(h / h.max(), edges, fill=True, color="#bdbdbd", label=f"removed by Charon (n={len(rem):,})")
    for m, ls in (("charon", "-"), ("deacon", "--")):
        v = d.loc[d[m], col]; h, _ = np.histogram(v, edges)
        ax.stairs(h / max(h.max(), 1), edges, lw=1.6, ls=ls, color="#6a1b9a", label=f"{LAB[m]} leaks (n={len(v):,})")
    ax.set_ylim(0, 1.25)
    ax.axvline(cut, color="#333", lw=1, ls=":"); ax.text(cut, ax.get_ylim()[1] * 0.97, " " + cutlab, fontsize=8, va="top")
    if logx: ax.set_xscale("log")
    ax.set_yticks([]); ax.set_ylabel("each scaled to its own peak", fontsize=8); ax.set_xlabel(xlabel); ax.set_title(title, fontsize=10.5, loc="left"); ax.legend(fontsize=7.5, frameon=False, loc="upper right")
ax = fig.add_subplot(gs[0, 2:4]); tag(ax, "b"); clean(ax)
dist(ax, R[R.group == "R10"], "q", np.arange(7, 30.25, 0.25), False, 10, "Q10", "R10: leaks sit at the quality floor", "mean read quality (Phred)")
ax = fig.add_subplot(gs[0, 4:6]); tag(ax, "c"); clean(ax)
dist(ax, R[R.group == "R9 2021"], "L", np.logspace(np.log10(140), np.log10(2e5), 70), True, 140, "140 bp", "R9 2021: leaks sit at the length floor", "read length (bp)")

# ---- d: per-sample table
ax = fig.add_subplot(gs[1, :]); ax.axis("off"); ax.text(-0.04, 1.06, "d", transform=ax.transAxes, fontsize=15, fontweight="bold")
ax.set_title("Possible-human / strong-human leaks per sample. Q7 and Q10 counts; rate = possible-human leaks per million reads at Q10 "
             "(R9 was deposited at Q10, so its Q7 and Q10 counts barely differ)", fontsize=10, loc="left", x=0.0)
hdr = ["chemistry", "sample", "reads (Q10)"]
for m in METH: hdr += [f"{LAB[m]}\nQ7", f"{LAB[m]}\nQ10", f"{LAB[m]}\nper M"]
def pm(k, n): return "0" if k == 0 else (f"{1e6 * k / n:,.0f}" if 1e6 * k / n >= 10 else f"{1e6 * k / n:.1f}")
cells, colours = [], []
for g, S in G.items():
    for s_ in S + ["total"]:
        sub = C[C.group == g] if s_ == "total" else C[C["sample"] == s_]
        n = int(sub[sub.method == "charon"].n10.sum())
        row = [g, s_, f"{n / 1e6:.2f}M"]
        for m in METH:
            d = sub[sub.method == m]
            row += [f"{d.possible7.sum():,} / {d.strong7.sum():,}", f"{d.possible.sum():,} / {d.strong.sum():,}", pm(d.possible.sum(), n)]
        cells.append(row)
        base = "#e0e0e0" if s_ == "total" else ("#fff3e8" if g == "R9 2021" else "#f7f7f7")
        colours.append([base] * 3 + [base, base, base] * len(METH))
tb = ax.table(cellText=cells, colLabels=hdr, cellColours=colours, loc="upper center", cellLoc="center",
              colWidths=[0.075, 0.07, 0.07] + [0.085, 0.075, 0.06] * len(METH), bbox=[0.0, -0.02, 1.0, 1.0])
tb.auto_set_font_size(False); tb.set_fontsize(8.5)
for (i, j), c in tb.get_celld().items():
    c.set_edgecolor("white")
    if i == 0: c.set_text_props(fontweight="bold", fontsize=8); c.set_facecolor("#d9d9d9"); c.set_height(c.get_height() * 1.5)
    elif cells[i - 1][1] == "total": c.set_text_props(fontweight="bold")
    if i > 0 and j >= 3 and (j - 3) % 3 == 1: c.set_text_props(fontweight="bold")
fig.suptitle("Where the residue comes from", x=0.05, ha="left", fontsize=15, fontweight="600")
fig.text(0.05, 0.935, f"{len(samples)} HPRC samples: " + ", ".join(f"{len(v)} {k}" for k, v in G.items())
         + " (R10.4.1 / dorado; R9.4.1 / guppy 6). Possible human = strong + weak + cannot exclude.", fontsize=8.5, color="#777")
fig.savefig(OUT, dpi=220, bbox_inches="tight"); print(f"wrote {OUT}")
