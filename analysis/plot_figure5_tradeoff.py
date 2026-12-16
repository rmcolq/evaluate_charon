#!/usr/bin/env python3
"""Figure 5a0: the privacy cost against the scientific cost, for every method.

Two datasets joined by the threshold, because neither alone has both axes:
  y  HPRC possible-human reads released per million reads passing the filter (the privacy cost)
  x  Hall simulated-metagenome microbial reads retained (the scientific cost)

Raising the threshold only ever removes reads from the released set, so the sweep upward from
Charon's default is computable from the released set alone. Going below the default would need
categories for reads Charon currently holds back, which needs the stratified BLAST sample of
uncalled reads; the curve is therefore drawn from the default upward only.

Truth for the Hall set comes from the Badread headers: each read carries the accession it was
simulated from. Human = the chromosomes and unplaced scaffolds of the human assembly.

The comparators run at one setting each, so they are points; Charon has a curve because its
threshold is a dial. Drawn in the corner where every method actually sits (>99.5% retained),
because on full axes the whole comparison collapses into one pixel column.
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


def comparator_recall(hall_dir, methods, human_prefixes):
    """Microbial reads retained by each comparator, on the same reads and truth as Charon's curve."""
    truth = {}
    with open(os.path.join(hall_dir, "metagenome.headers")) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 2:
                continue
            rid = p[0][1:] if p[0].startswith("@") else p[0]
            truth[rid] = p[1].split(",")[0].startswith(human_prefixes)
    out = {}
    for m, path in methods.items():
        if not os.path.exists(path):
            print(f"  (no {m} output at {path})")
            continue
        d = pd.read_csv(path, sep="\t")
        d["human"] = d.read_id.map(truth)
        d = d.dropna(subset=["human"])
        mic = d[~d.human.astype(bool)]
        out[m] = float((mic.classification == "microbial").mean())
        print(f"  {m:<18}{out[m]*100:>9.3f}% microbial retained")
    return out


def hprc_leaks(outdir, manifest, samples, thresholds, min_q, min_len, method="charon"):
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
        k = pc.categorised_kept(outdir, s, method)
        k = k[(pc.snum(k, "read_mean_q") >= min_q) & (pc.snum(k, "read_length") >= min_len)]
        k = k[k.category.isin(POSSIBLE_HUMAN)]
        if "confidence" in k.columns:
            conf = np.sort(pd.to_numeric(k.confidence, errors="coerce").fillna(0).values)
            n = len(conf) - np.searchsorted(conf, thresholds, side="left")
        else:
            # the comparators have no confidence of their own: one setting, one count
            conf = np.zeros(len(k))
            n = np.full(len(thresholds), len(k), dtype=int)
        num[g] = num.get(g, np.zeros_like(thresholds)) + n
        if method == "charon":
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
    p.add_argument("--comparators", nargs="+", default=["deacon", "deacon_sensitive", "nohuman"])
    p.add_argument("--hall_comparators", help="if the comparators' Hall outputs live elsewhere")
    p.add_argument("--groups", nargs="+", default=["R9 2021", "R10"],
                   help="chemistry groups to draw, one panel each")
    p.add_argument("--xmin", type=float, default=99.5,
                   help="left edge of the retained-reads axis; every method sits above it")
    p.add_argument("-o", "--out", default="figure5_tradeoff.png")
    p.add_argument("--table")
    a = p.parse_args()

    ts = np.arange(a.default_threshold, a.max_threshold + 1)
    print("Charon, swept:")
    recall = hall_recall(a.hall, ts, tuple(a.human_prefixes))
    num, den = hprc_leaks(a.outdir, a.manifest, a.samples, ts, a.min_q, a.min_length)

    print("Comparators, same reads and truth:")
    comp_paths = {m: os.path.join(a.hall_comparators or a.hall, f"simulated_ont.{m}.out")
                  for m in a.comparators}
    comp_recall = comparator_recall(a.hall, comp_paths, tuple(a.human_prefixes))
    comp_leaks = {}
    for m in comp_recall:
        n, d = hprc_leaks(a.outdir, a.manifest, a.samples, np.array([0]), a.min_q, a.min_length, method=m)
        comp_leaks[m] = {g: (n[g][0], d[g]) for g in n}

    rows = []
    for g in num:
        for i, t in enumerate(ts):
            rows.append(dict(method="charon", setting=f"threshold {int(t)}", group=g,
                             leaks=int(num[g][i]), reads=den[g],
                             leaks_per_million=num[g][i] / den[g] * 1e6,
                             hall_microbial_recall=recall[i]))
    for m, r in comp_recall.items():
        for g, (n, d) in comp_leaks[m].items():
            rows.append(dict(method=m, setting="default", group=g, leaks=int(n), reads=d,
                             leaks_per_million=n / d * 1e6 if d else 0, hall_microbial_recall=r))
    T = pd.DataFrame(rows)
    if a.table:
        T.to_csv(a.table, sep="\t", index=False)
        print(f"wrote {a.table}  ({len(T)} rows)")

    # ---- figure: one panel per chemistry, in the corner where the methods live ----
    groups = [g for g in a.groups if g in num]
    FLOOR = 0.04
    fig, axes = plt.subplots(1, len(groups), figsize=(5.4 * len(groups), 4.8), sharey=True)
    axes = np.atleast_1d(axes)
    MCOL = {"charon": "#1b3a6b", "deacon": "#c2410c",
            "deacon_sensitive": "#ea8a4f", "nohuman": "#2e7d32"}

    for ax, g in zip(axes, groups):
        y = np.maximum(num[g] / den[g] * 1e6, FLOOR)
        keep = recall * 100 >= a.xmin
        ax.plot(recall[keep] * 100, y[keep], "-", color=MCOL["charon"], lw=2, zorder=3)
        ax.plot(recall[0] * 100, y[0], "o", ms=11, color=MCOL["charon"],
                mec="white", mew=1.4, zorder=5)
        ax.annotate("charon", (recall[0] * 100, y[0]), fontsize=9, fontweight="bold",
                    color=MCOL["charon"], ha="center", va="bottom",
                    xytext=(0, 11), textcoords="offset points")
        placed = []   # labels of points that sit on top of each other need pushing apart
        for m, r in comp_recall.items():
            n, d = comp_leaks[m].get(g, (0, 0))
            if not d:
                continue
            v = max(n / d * 1e6, FLOOR)
            ax.plot(r * 100, v, "D", ms=8, color=MCOL.get(m, "#777"),
                    mec="white", mew=1.2, zorder=5)
            clash = sum(1 for pr, pv in placed
                        if abs(pr - r) < .05 and abs(np.log10(pv) - np.log10(v)) < .25)
            ax.annotate(m, (r * 100, v), fontsize=8.5, color=MCOL.get(m, "#777"),
                        ha="left", va="center",
                        xytext=(10, -13 * clash), textcoords="offset points")
            placed.append((r, v))
        ax.set_yscale("log")
        ax.set_xlim(a.xmin, 100.03)
        ax.set_xlabel("microbial reads retained (%)")
        ax.set_title(g, fontsize=11, loc="left")
        ax.grid(alpha=.25, lw=.6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(f"human reads released per million (Q{a.min_q:g})")
    axes[0].annotate("released none", (a.xmin + .01, FLOOR * 1.12), fontsize=7, color="#888")
    fig.suptitle("What each method releases, against what it keeps", fontsize=12.5,
                 x=.008, ha="left", y=.985)
    fig.text(.008, .016,
             f"Charon's line sweeps its confidence threshold from {a.default_threshold} upward "
             f"(tightening); the comparators run at one setting each, so they are points.",
             fontsize=6.9, color="#555")
    fig.text(.008, .004,
             f"Both axes are measured, on different datasets, joined only by the method. "
             f"x is cut at {a.xmin:g}%: every method sits above it.",
             fontsize=6.9, color="#555")
    fig.tight_layout(rect=[0, .058, 1, .955])
    fig.savefig(a.out, dpi=170)
    print(f"wrote {a.out}")

    print(f"\n{'group':<10}{'method':<18}{'retained':>10}{'leaks/M':>12}{'x charon':>10}")
    for g in groups:
        base = num[g][0] / den[g] * 1e6
        print(f"{g:<10}{'charon':<18}{recall[0]*100:>9.3f}%{base:>12.2f}{'1x':>10}")
        for m, r in comp_recall.items():
            n, d = comp_leaks[m].get(g, (0, 0))
            if not d:
                continue
            v = n / d * 1e6
            ratio = f"{v/base:.0f}x" if base > 0 else "-"
            print(f"{'':<10}{m:<18}{r*100:>9.3f}%{v:>12.2f}{ratio:>10}")


if __name__ == "__main__":
    main()
