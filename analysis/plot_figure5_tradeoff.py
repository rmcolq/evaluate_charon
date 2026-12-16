#!/usr/bin/env python3
"""Figure 5a0: what raising Charon's confidence threshold costs.

Two datasets joined by the threshold, because neither alone has both axes:
  y  HPRC possible-human reads released per million reads passing the filter (the privacy cost)
  x  Hall simulated-metagenome microbial reads retained (the scientific cost)

Raising the threshold only ever removes reads from the released set, so the sweep upward from
Charon's default is computable from the released set alone. Going below the default would need
categories for reads Charon currently holds back, which needs the stratified BLAST sample of
uncalled reads; the curve is therefore drawn from the default upward only.

Truth for the Hall set comes from the Badread headers: each read carries the accession it was
simulated from. Human = the chromosomes and unplaced scaffolds of the human assembly.
"""
import argparse, os, re, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_common as pc
from chemistry_groups import chemistry_groups, ordered

POSSIBLE_HUMAN = ["strong_human", "weak_human", "cannot_exclude"]
COL = {"R10": "#c2410c", "R9 2021": "#1b3a6b", "R9 2022": "#2e7d32"}
HUMAN_PREFIXES = ("CM", "JAHRJT")   # KOREF_S1v2.1: chromosomes and unplaced scaffolds


def hall_recall(hall_dir, thresholds, human_prefixes):
    """Microbial reads retained at each confidence threshold, as a fraction of true microbial."""
    truth = {}
    with open(os.path.join(hall_dir, "metagenome.headers")) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 2:
                continue
            rid = p[0][1:] if p[0].startswith("@") else p[0]
            truth[rid] = p[1].split(",")[0].startswith(human_prefixes)
    h = pd.read_csv(os.path.join(hall_dir, "charon_results.tsv"), sep="\t", header=None,
                    usecols=[1, 2, 6], names=["read_id", "call", "confidence"], dtype={2: str})
    h["human"] = h.read_id.map(truth)
    h = h.dropna(subset=["human"])
    n_mic = int((~h.human.astype(bool)).sum())
    conf = np.sort(pd.to_numeric(
        h.loc[(h.call == "microbial") & (~h.human.astype(bool)), "confidence"],
        errors="coerce").fillna(0).values)
    retained = len(conf) - np.searchsorted(conf, thresholds, side="left")
    print(f"Hall: {len(h):,} reads, {n_mic:,} truly microbial, "
          f"{retained[0]:,} retained at threshold {thresholds[0]}")
    return retained / n_mic


def hprc_leaks(outdir, manifest, samples, thresholds, min_q, min_len):
    """Possible-human reads released per million, by chemistry group, at each threshold."""
    groups = chemistry_groups(manifest)
    samples = samples or [s for s in pc.discover_samples(outdir) if s != "ont" and s in groups]
    num, den = {}, {}
    for s in samples:
        g = groups[s]
        out = os.path.join(outdir, "ont", s, f"{s}_charon.out")
        total = 0
        with open(out) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                try:
                    if float(p[5]) >= min_q and int(p[3]) >= min_len:
                        total += 1
                except ValueError:
                    continue
        den[g] = den.get(g, 0) + total
        k = pc.categorised_kept(outdir, s, "charon")
        k = k[(pc.snum(k, "read_mean_q") >= min_q) & (pc.snum(k, "read_length") >= min_len)]
        k = k[k.category.isin(POSSIBLE_HUMAN)]
        conf = np.sort(pd.to_numeric(k.confidence, errors="coerce").fillna(0).values)
        n = len(conf) - np.searchsorted(conf, thresholds, side="left")
        num[g] = num.get(g, np.zeros_like(thresholds)) + n
        print(f"  {s:<9}{g:<9}{total:>10,} reads   {len(conf):>4} possible human")
    return num, den


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", required=True, help="HPRC evaluation run directory for one read type")
    p.add_argument("--hall", required=True, help="Hall simulated metagenome directory "
                                                 "(metagenome.headers, charon_results.tsv)")
    p.add_argument("--manifest", default="../manifests/human_nanopore.csv")
    p.add_argument("--samples", nargs="+")
    p.add_argument("--min_q", type=float, default=10.0)
    p.add_argument("--min_length", type=int, default=140)
    p.add_argument("--default_threshold", type=int, default=7, help="Charon's calling threshold")
    p.add_argument("--max_threshold", type=int, default=255)
    p.add_argument("--human_prefixes", nargs="+", default=list(HUMAN_PREFIXES),
                   help="accession prefixes that are human in the Hall truth set")
    p.add_argument("-o", "--out", default="figure5_tradeoff.png")
    p.add_argument("--table")
    a = p.parse_args()

    ts = np.arange(a.default_threshold, a.max_threshold + 1)
    recall = hall_recall(a.hall, ts, tuple(a.human_prefixes))
    num, den = hprc_leaks(a.outdir, a.manifest, a.samples, ts, a.min_q, a.min_length)

    rows = []
    for g in num:
        for i, t in enumerate(ts):
            rows.append(dict(threshold=int(t), group=g, leaks=int(num[g][i]),
                             reads=den[g], leaks_per_million=num[g][i] / den[g] * 1e6,
                             hall_microbial_recall=recall[i]))
    T = pd.DataFrame(rows)
    if a.table:
        T.to_csv(a.table, sep="\t", index=False)
        print(f"wrote {a.table}  ({len(T)} rows)")

    FLOOR = 0.02
    fig, ax = plt.subplots(figsize=(6.6, 4.8))
    for g in ["R9 2021", "R9 2022", "R10"]:
        if g not in num:
            continue
        y = np.maximum(num[g] / den[g] * 1e6, FLOOR)
        ax.plot(recall * 100, y, "-", color=COL.get(g, "#555"), lw=2,
                label=f"{g}   ({den[g]/1e6:.1f}M reads)", zorder=3)
        ax.plot(recall[0] * 100, y[0], "o", ms=7, color=COL.get(g, "#555"), zorder=4)
    ax.axvline(recall[0] * 100, color="#999", lw=.8, ls=":", zorder=1)
    ax.annotate(f"Charon's default (confidence {a.default_threshold})",
                (recall[0] * 100, FLOOR * 1.5), fontsize=8, color="#444",
                ha="right", xytext=(-7, 0), textcoords="offset points")
    ax.set_yscale("log")
    ax.set_xlabel("microbial reads retained (%), Hall simulated metagenome")
    ax.set_ylabel(f"human reads released per million (HPRC, Q{a.min_q:g})")
    ax.set_title("The cost of raising Charon's confidence threshold", fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    ax.grid(alpha=.25, lw=.6); ax.spines[["top", "right"]].set_visible(False)
    fig.text(.008, .006,
             f"Threshold swept {a.default_threshold}-{a.max_threshold}. The floor marks zero on a log axis. "
             "Below the default needs categories for reads Charon holds back, which this run does not have.",
             fontsize=6.8, color="#555")
    fig.tight_layout(rect=[0, .04, 1, 1])
    fig.savefig(a.out, dpi=170)
    print(f"wrote {a.out}")

    print(f"\n{'group':<12}" + "".join(f"t={t}".rjust(11) for t in (7, 20, 50, 100)))
    for g in num:
        vals = [num[g][list(ts).index(t)] / den[g] * 1e6 for t in (7, 20, 50, 100) if t in ts]
        print(f"{g:<12}" + "".join(f"{v:>11.2f}" for v in vals))
    print(f"{'Hall recall':<12}" + "".join(f"{recall[list(ts).index(t)]*100:>10.2f}%"
                                           for t in (7, 20, 50, 100) if t in ts))


if __name__ == "__main__":
    main()
