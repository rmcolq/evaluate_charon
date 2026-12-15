#!/usr/bin/env python3
"""Extended Data figure: every possible-human read that any classifier releases at Q10 from the modern
nanopore data (R10.4.1 and the R9.4.1 runs after 2021), one read at a time.

  a  read length against Charon's compression ratio, over the density of human reads Charon removed
     (a 5% sample); one numbered marker per leaked read, coloured by category, marker by chemistry.
  b  one row per read: which classifiers released it, length, quality, compression, locus, T2T repeat
     class of its alignment, and the mapping and BLAST evidence behind its category.

On the 10-sample preview this is 13 reads; the residue of modern data is small enough to list.
Chemistry groups come from the manifest (chemistry_groups.py). The repeat classes come from
bin/annotation_class.py prepare (the same table the pipeline's --annotation uses).

  analysis/plot_ed_modern_leaks.py --outdir results/ont --manifest manifests/human_nanopore.csv \
      --annotation annotation_classes.tsv.gz -o ed_modern_leaks.png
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
ap.add_argument("--annotation", required=True,
                help="repeat-class intervals from bin/annotation_class.py prepare; used where the leak tables have no annotation_class column")
ap.add_argument("--samples", nargs="+", default=None, help="default: every sample found in --outdir")
ap.add_argument("--charon_out", default="{outdir}/ont/{sample}/{sample}_charon.out",
                help="Charon's per-read report; {outdir} and {sample} are filled in")
ap.add_argument("--min_q", type=float, default=10.0, help="quality floor applied to the leaks")
ap.add_argument("-o", "--output", default="ed_modern_leaks.png")
args = ap.parse_args()
B = args.outdir; ANN = args.annotation
samples = args.samples or [s for s in pc.discover_samples(B) if s != "ont"]
G = {g: v for g, v in ordered(chemistry_groups(args.manifest), samples).items() if g != "R9 2021"}
METH = ["charon", "deacon", "deacon_sensitive", "nohuman"]
ML = {"charon": "Charon", "deacon": "deacon", "deacon_sensitive": "deacon sens.", "nohuman": "nohuman"}
PH = ["strong_human", "weak_human", "cannot_exclude"]
CAT = {"strong_human": "#b2182b", "weak_human": "#ef8a62", "cannot_exclude": "#6a1b9a"}

bg, low, hi = [], [], []
for g, S in G.items():
    for s in S:
        r = pd.read_csv(args.charon_out.format(outdir=B, sample=s), sep="\t", header=None,
                        usecols=[0, 1, 2, 3, 5, 7], names=["st", "id", "cls", "L", "q", "c"], dtype={"id": str})
        for x in "Lqc": r[x] = pd.to_numeric(r[x], errors="coerce")
        r = r[(r.q >= 7) & (r.L >= 140)]
        bg.append(r[(r.st == "C") & (r.cls == "human")].sample(frac=0.05, random_state=1).assign(group=g))
        cmap = dict(zip(r.id, r.c)); rel = {}
        for m in METH:
            k = pc.categorised_kept(B, s, m); k = k[k.category.isin(PH)].copy()
            k["q"] = pc.snum(k, "read_mean_q"); k["L"] = pc.snum(k, "read_length"); k = k[(k.q >= 7) & (k.L >= 140)]
            for _, row in k.iterrows():
                rid = str(row.read_id)
                if rid not in rel: rel[rid] = dict(row, sample=s, group=g, methods=set())
                rel[rid]["methods"].add(m)
        for rid, d in rel.items():
            d["c"] = cmap.get(rid, np.nan)   # Charon's compression for every read, comparable with the background
            (hi if d["q"] >= args.min_q else low).append(d)
bg = pd.concat(bg); low = pd.DataFrame(low); hi = pd.DataFrame(hi)

# annotation class of each Q10+ read's alignment
a = pd.read_csv(ANN, sep="\t")
def ann(r):
    try: s0, e0 = int(r.ref_start), int(r.ref_end)
    except Exception: return "unmapped"
    if r.ref_name == "chrM": return "mitochondrial"
    pipeline = r.get("annotation_class")              # the pipeline's own column, when run with --annotation
    if isinstance(pipeline, str) and pipeline: return pipeline.replace("_", " ")
    x = a[(a.chrom == r.ref_name) & (a.start < e0) & (a.end > s0)]
    if not len(x): return "unique"
    ov = x.assign(o=np.minimum(x.end, e0) - np.maximum(x.start, s0)).groupby("class").o.sum() / (e0 - s0)
    top = ov.idxmax(); return top.replace("_", " ") if ov.max() >= 0.5 else f"{top.replace('_', ' ')} (part)"
hi["annot"] = hi.apply(ann, axis=1)
def evidence(r):
    bl = "BLAST human {:.0f}%".format(r.human_pident) if str(r.blast_human) == "True" and pd.notna(r.human_pident) else "no human BLAST hit"
    nm = r.nonhuman_name if isinstance(r.nonhuman_name, str) else ""
    nm = {"eukaryotic synthetic construct": "synthetic construct", "Narcissus hybrid cultivar": "Narcissus"}.get(nm, nm)
    nh = f"; top non-human: {nm[:22]}" if nm else ""
    return f"MAPQ {int(r.mapq) if pd.notna(r.mapq) else '-'}, {bl}{nh}"
hi["evidence"] = hi.apply(evidence, axis=1)
hi = hi.sort_values(["group", "c"]).reset_index(drop=True)

fig = plt.figure(figsize=(17, 12))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.05], hspace=0.22)
ax = fig.add_subplot(gs[0])
for side in ("top", "right"): ax.spines[side].set_visible(False)
ax.hexbin(bg.L, bg.c, xscale="log", gridsize=70, bins="log", cmap="Greys", mincnt=1, extent=(np.log10(140), np.log10(3e5), 0, 0.6))
for _, r in hi.iterrows():
    ax.scatter(r.L, r.c, s=150, marker="o" if r.group == "R10" else "^", color=CAT[r.category], edgecolor="black", lw=0.8, zorder=4)
for i, r in hi.iterrows():
    ax.annotate(str(i + 1), (r.L, r.c), xytext=(6, 4), textcoords="offset points", fontsize=8.5, fontweight="bold", zorder=5)
ax.axhline(0.25, color="#555", ls=":", lw=1); ax.text(150, 0.255, "guard compression 0.25", fontsize=8, color="#555")
ax.set_xscale("log"); ax.set_xlim(140, 3e5); ax.set_ylim(0, 0.6)
ax.set_xlabel("read length (bp)"); ax.set_ylabel("compression ratio (lower = more repetitive)")
ax.text(-0.06, 1.03, "a", transform=ax.transAxes, fontsize=16, fontweight="bold")
hand = [Line2D([], [], marker="h", ls="", ms=10, mfc="#888", mec="none", label="human reads Charon removed (5% sample, density)"),
]
hand += [Line2D([], [], marker="o", ls="", ms=9, mfc=CAT[c], mec="black", label=c.replace("_", " ") + " (Q10+)") for c in CAT]
hand += [Line2D([], [], marker="o", ls="", ms=9, mfc="white", mec="black", label="R10"), Line2D([], [], marker="^", ls="", ms=9, mfc="white", mec="black", label="R9, after 2021")]
ax.legend(handles=hand, fontsize=8.5, frameon=False, loc="upper right", ncol=2)

# b: per-read rows
ax2 = fig.add_subplot(gs[1]); ax2.axis("off")
ax2.text(-0.06, 1.0, "b", transform=ax2.transAxes, fontsize=16, fontweight="bold")
cols = ["#", "chem.", "sample", "category"] + [ML[m] for m in METH] + ["length", "Q", "compr.", "locus", "repeat class", "evidence"]
rows = []
for i, r in hi.iterrows():
    loc = ("chrM:" + f"{int(r.ref_start):,}") if r.ref_name == "chrM" else (f"{r.ref_name}:{int(r.ref_start) / 1e6:.2f} Mb" if pd.notna(r.ref_start) else "unmapped")
    rows.append([str(i + 1), r.group, r["sample"], r.category.replace("_", " ")] + ["●" if m in r.methods else "" for m in METH]
                + [f"{int(r.L):,}", f"{r.q:.1f}", f"{r.c:.3f}", loc, r.annot, r.evidence])
tb = ax2.table(cellText=rows, colLabels=cols, loc="upper center", cellLoc="center", bbox=[0, 0, 1, 0.97],
               colWidths=[0.02, 0.045, 0.055, 0.075, 0.042, 0.042, 0.055, 0.048, 0.045, 0.03, 0.038, 0.08, 0.085, 0.34])
tb.auto_set_font_size(False); tb.set_fontsize(7.6)
for (i, j), c in tb.get_celld().items():
    c.set_edgecolor("#e6e6e6")
    if i == 0: c.set_facecolor("#d9d9d9"); c.set_text_props(fontweight="bold")
    else:
        if j == 3: c.set_text_props(color=CAT[hi.loc[i - 1, "category"]], fontweight="bold")
        if j == len(cols) - 1: c.set_text_props(ha="left"); c._loc = "left"
fig.suptitle(f"Every human read that leaks at Q{args.min_q:g} from modern nanopore data (R10.4.1, R9.4.1 after 2021), any classifier", x=0.05, ha="left", fontsize=14, fontweight="600")
fig.text(0.05, 0.94, f"Q{args.min_q:g} / 140 bp. All {len(hi)} distinct possible-human reads released by any of 4 classifiers across {sum(map(len, G.values()))} samples ("
         + ", ".join(f"{len(v)} {k}" for k, v in G.items()) + ").", fontsize=8.5, color="#777")
fig.savefig(args.output, dpi=220, bbox_inches="tight")
print(len(hi), "Q10+ reads;", len(low), "sub-Q10 R10 leaks"); print(hi[["group", "sample", "category", "L", "q", "c", "annot"]].to_string())
