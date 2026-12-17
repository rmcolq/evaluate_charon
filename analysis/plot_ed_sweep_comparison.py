#!/usr/bin/env python3
"""Extended Data: which per-read score makes the best dial for trading privacy against yield?

Charon's confidence is built from per-read k-mer evidence that it also reports directly. Tightening
either one trades microbial sequence for human reads released, but not at the same rate.

Read this narrowly. It compares the three as DIALS APPLIED ACROSS DATASETS: the cost is measured on
Hall and the benefit on HPRC. It does NOT show that confidence carries the discriminating signal.
Asked the other question -- how well does each score separate human from microbial on one dataset
with known truth -- the raw unique-proportion difference does at least as well as confidence and
on Hall artificial does better (0 human reads above the threshold that retains 99.9% of microbial,
against 110 for confidence alone). The bulk task there is nearly trivial: every score reaches an
AUC above 0.999.

So the honest claim is about efficiency of a dial, not about where the information lives. Charon's
decision rule already uses the unique proportions directly (host_unique_prop_lo_threshold,
min_proportion_difference), so "the probability model versus the k-mer difference" is not a choice
the classifier actually makes.

Three dials, swept over the same released reads with the same filter:

  confidence        Charon's own score
  unique_prop_diff  human minus microbial unique k-mer proportion, the raw evidence
  p_human           the per-read human probability

a  All three on the axes of the main trade-off figure. A better dial hugs the top right: it sheds
   human reads while giving up little microbial sequence.
b  What a given reduction in human reads released costs in microbial sequence.

Both axes are measured, on different datasets, joined only by the method: x is Hall against its
own truth, y is HPRC. That is the same caveat the main figure carries.
"""
import argparse, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_figure5_tradeoff import (SWEEPS, sweep_grid, hall_truth, hall_recall, hprc_leaks,
                                   _released, comparator_recall)

COL = {"confidence": "#1b3a6b", "unique_prop_diff": "#b45309", "p_human": "#6b7280"}
NAME = {"confidence": "confidence (Charon's score)",
        "unique_prop_diff": "human − microbial unique k-mer proportion",
        "p_human": "p(human)"}


def cost_of(recall, leaks, factor):
    """Microbial sequence given up to divide the human leak rate by `factor`.

    None when the sweep never gets there, which is itself a result: a dial that cannot reach a
    reduction at any setting is not a usable dial.
    """
    start_r, start_l = recall[0], leaks[0]
    if start_l == 0:
        return None
    target = 0.0 if np.isinf(factor) else start_l / factor
    hit = np.where(leaks <= target)[0]
    if not len(hit):
        return None
    return (start_r - recall[hit[0]]) * 100


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", required=True)
    p.add_argument("--hall", required=True)
    p.add_argument("--hall_dataset", default="artificial_ont")
    p.add_argument("--hall_truth", required=True)
    p.add_argument("--manifest", default="../manifests/human_nanopore.csv")
    p.add_argument("--samples", nargs="+")
    p.add_argument("--group", default="R9 2021",
                   help="chemistry group to draw: the one with enough leaks to separate the dials")
    p.add_argument("--min_q", type=float, default=10.0)
    p.add_argument("--min_length", type=int, default=140)
    p.add_argument("--default_threshold", type=int, default=7)
    p.add_argument("--max_threshold", type=int, default=255)
    p.add_argument("--human_prefixes", nargs="+", default=["CM", "JAHRJT"])
    p.add_argument("--comparators", nargs="+", default=["deacon", "deacon_sensitive", "nohuman"])
    p.add_argument("--sweeps", nargs="+", default=["confidence", "unique_prop_diff", "p_human"])
    p.add_argument("--xmin", type=float, default=90.0)
    p.add_argument("-o", "--out", default="ed_sweep_comparison.png")
    p.add_argument("--table")
    a = p.parse_args()

    truth = hall_truth(a.hall_truth, tuple(a.human_prefixes))
    src = _released(a.hall, a.hall_dataset, "charon", a.min_q, a.min_length)

    curves, rows = {}, []
    for sw in a.sweeps:
        spec = SWEEPS[sw]
        ts = (np.arange(a.default_threshold, a.max_threshold + 1) if sw == "confidence"
              else sweep_grid([spec["value"](src)], rising=spec["rising"]))
        print(f"\n--- {sw} ({len(ts)} thresholds) ---")
        recall = hall_recall(a.hall, a.hall_dataset, truth, ts, a.min_q, a.min_length, sw)
        num, den = hprc_leaks(a.outdir, a.manifest, a.samples, ts, a.min_q, a.min_length, sweep=sw)
        if a.group not in num:
            print(f"  (no {a.group} samples)")
            continue
        leaks = num[a.group] / den[a.group] * 1e6
        curves[sw] = (recall, leaks)
        for t, r, l in zip(ts, recall, leaks):
            rows.append(dict(sweep=sw, threshold=t, group=a.group,
                             hall_microbial_recall=r, leaks_per_million=l))

    print("\nComparators (context only, one setting each):")
    comp = comparator_recall(a.hall, a.hall_dataset, truth, a.comparators, a.min_q, a.min_length)
    comp_leaks = {}
    for m in comp:
        n, d = hprc_leaks(a.outdir, a.manifest, a.samples, np.array([0]), a.min_q, a.min_length,
                          method=m, sweep="confidence")
        if a.group in n:
            comp_leaks[m] = n[a.group][0] / d[a.group] * 1e6

    T = pd.DataFrame(rows)
    if a.table:
        T.to_csv(a.table, sep="\t", index=False)
        print(f"\nwrote {a.table}  ({len(T)} rows)")

    FLOOR = 0.04
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), gridspec_kw=dict(width_ratios=[1.45, 1]))

    # ---- a: the three dials on the main figure's axes ----
    ax = axes[0]
    for m, r in comp.items():
        if m in comp_leaks:
            ax.plot(r * 100, max(comp_leaks[m], FLOOR), "D", ms=6, color="#cbd5e1",
                    mec="#94a3b8", mew=.8, zorder=2)
            ax.annotate(m, (r * 100, max(comp_leaks[m], FLOOR)), fontsize=7, color="#94a3b8",
                        ha="center", va="bottom", xytext=(0, 8), textcoords="offset points")
    for sw, (recall, leaks) in curves.items():
        keep = recall * 100 >= a.xmin
        ax.plot(recall[keep] * 100, np.maximum(leaks[keep], FLOOR), "-", lw=2.2,
                color=COL[sw], label=NAME[sw], zorder=4)
    if curves:
        r0, l0 = list(curves.values())[0]
        ax.plot(r0[0] * 100, max(l0[0], FLOOR), "o", ms=11, color="#111", mec="white", mew=1.4,
                zorder=6)
        ax.annotate("Charon's default\n(every dial starts here)", (r0[0] * 100, max(l0[0], FLOOR)),
                    fontsize=7.5, ha="right", va="center", color="#111",
                    xytext=(-14, 0), textcoords="offset points")
    ax.set_yscale("log"); ax.set_xlim(a.xmin, 99.6)
    ax.set_xlabel("microbial reads retained (%)")
    ax.set_ylabel(f"human reads released per million (Q{a.min_q:g})")
    ax.set_title(f"a   Three dials, same reads  ({a.group})", fontsize=11, loc="left")
    ax.annotate("released none", (a.xmin + .1, FLOOR * 1.12), fontsize=7, color="#888")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.grid(alpha=.25, lw=.6); ax.spines[["top", "right"]].set_visible(False)

    # ---- b: what each reduction costs ----
    ax = axes[1]
    factors = [10, 100, np.inf]
    flab = ["10x fewer", "100x fewer", "none at all"]
    width = .26
    for j, sw in enumerate([s for s in a.sweeps if s in curves]):
        recall, leaks = curves[sw]
        vals, miss = [], []
        for f in factors:
            c = cost_of(recall, leaks, f)
            vals.append(0 if c is None else c)
            miss.append(c is None)
        xpos = np.arange(len(factors)) + (j - 1) * width
        ax.bar(xpos, vals, width=width * .92, color=COL[sw], label=NAME[sw])
        for x, v, mi in zip(xpos, vals, miss):
            if mi:
                ax.annotate("never\nreaches", (x, .12), fontsize=6.5, color=COL[sw],
                            ha="center", va="bottom", rotation=90)
            else:
                ax.annotate(f"{v:.2f}", (x, v), fontsize=7, color="#333", ha="center",
                            va="bottom", xytext=(0, 2), textcoords="offset points")
    ax.set_xticks(range(len(factors))); ax.set_xticklabels(flab, fontsize=9)
    ax.set_xlabel("human reads released, relative to the default")
    ax.set_ylabel("microbial sequence given up (percentage points)")
    ax.set_title("b   What that privacy costs", fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    ax.grid(alpha=.25, lw=.6, axis="y"); ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle("Charon's own score is the cheapest dial for trading yield against privacy",
                 fontsize=12.5, x=.006, ha="left", y=.985)
    fig.text(.006, .012,
             f"All three dials tighten over the same released reads at Q{a.min_q:g}/{a.min_length}; "
             f"none can pull back a read Charon already held, so every curve starts at the default "
             f"and moves one way. x is Hall {a.hall_dataset.replace('_', ' ')} against its own "
             f"truth, y is HPRC {a.group}: measured on different data, joined only by the method. "
             f"This ranks the scores as dials, not by where the signal lives: on one dataset with "
             f"known truth the raw unique-proportion difference separates human from microbial at "
             f"least as well as confidence does.",
             fontsize=6.9, color="#555")
    fig.tight_layout(rect=[0, .045, 1, .95])
    fig.savefig(a.out, dpi=170)
    print(f"wrote {a.out}")

    print(f"\n{'dial':<40}{'10x fewer':>12}{'100x fewer':>13}{'none at all':>14}")
    for sw in [s for s in a.sweeps if s in curves]:
        recall, leaks = curves[sw]
        cells = []
        for f in factors:
            c = cost_of(recall, leaks, f)
            cells.append("never" if c is None else f"{c:.2f} pp")
        print(f"{NAME[sw]:<40}{cells[0]:>12}{cells[1]:>13}{cells[2]:>14}")


if __name__ == "__main__":
    main()
