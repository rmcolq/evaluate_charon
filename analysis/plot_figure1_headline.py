#!/usr/bin/env python3
"""Figure 1 (data panels): almost no human reads remain, and every one is accounted for.

b. Per-sample counts, by method, samples ordered by chemistry. Two marks per sample and method:
   possible human (the upper bound: strong + weak + cannot exclude) and confirmed human (the
   lower bound: strong human only). Log axis, because the methods differ by orders of magnitude.
c. Pooled rates with Wilson intervals, per chemistry: reads per million, and human bases per Gb.
   Bases matter for long reads, where one leaked read can carry tens of kb.
d. What each method releases that is genuinely non-human. The categories reward correct calls as
   well as penalising leaks, and HPRC's cell lines carry real EBV, so this is not an empty class.

Panel a is the evaluation-design schematic and is not drawn here.
"""
import argparse, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_common as pc
from chemistry_groups import chemistry_groups, ordered

POSSIBLE_HUMAN = ["strong_human", "weak_human", "cannot_exclude"]
CONFIRMED = ["strong_human"]
NON_HUMAN = ["strong_non_human", "weak_non_human"]
COL = {"charon": "#1b3a6b", "deacon": "#c2410c", "deacon_sensitive": "#ea8a4f",
       "nohuman": "#2e7d32"}
N = lambda d, c: pd.to_numeric(d[c], errors="coerce")


def wilson(k, n, z=1.96):
    """Wilson score interval: behaves at k=0, which matters here more than anywhere."""
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def input_reads(outdir, sample, min_q, min_len):
    total = 0
    with open(os.path.join(outdir, "ont", sample, f"{sample}_charon.out")) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            try:
                if float(p[5]) >= min_q and int(p[3]) >= min_len:
                    total += 1
            except ValueError:
                continue
    return total


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", required=True)
    p.add_argument("--manifest", default="../manifests/human_nanopore.csv")
    p.add_argument("--samples", nargs="+")
    p.add_argument("--methods", nargs="+", default=["charon", "deacon", "deacon_sensitive", "nohuman"])
    p.add_argument("--min_q", type=float, default=10.0)
    p.add_argument("--min_length", type=int, default=140)
    p.add_argument("-o", "--out", default="figure1_headline.png")
    p.add_argument("--table")
    a = p.parse_args()

    groups = chemistry_groups(a.manifest)
    samples = a.samples or [s for s in pc.discover_samples(a.outdir) if s != "ont" and s in groups]
    by_group = ordered(groups, samples)
    order = [g for g in ["R10", "R9 2022", "R9 2021"] if by_group.get(g)]
    flat = [(g, s) for g in order for s in by_group[g]]

    rows = []
    for g, s in flat:
        n_in = input_reads(a.outdir, s, a.min_q, a.min_length)
        for m in a.methods:
            k = pc.categorised_kept(a.outdir, s, m)
            if k is None:
                continue
            k = k[(pc.snum(k, "read_mean_q") >= a.min_q) & (pc.snum(k, "read_length") >= a.min_length)]
            ph = k[k.category.isin(POSSIBLE_HUMAN)]
            bases = int(N(ph, "read_length").fillna(0).sum())
            rows.append(dict(sample=s, group=g, method=m, input_reads=n_in,
                             released=len(k),
                             possible_human=int(k.category.isin(POSSIBLE_HUMAN).sum()),
                             confirmed_human=int(k.category.isin(CONFIRMED).sum()),
                             non_human=int(k.category.isin(NON_HUMAN).sum()),
                             not_assessed=int((k.category == "not_assessed").sum()),
                             human_bases=bases))
    T = pd.DataFrame(rows)
    if a.table:
        T.to_csv(a.table, sep="\t", index=False)
        print(f"wrote {a.table}  ({len(T)} rows)")

    fig = plt.figure(figsize=(13.4, 9.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[1.5, 1], hspace=.78, wspace=.26)

    # ---- b: per-sample counts ---------------------------------------
    ax = fig.add_subplot(gs[0, :])
    FLOOR = 0.4
    xs = np.arange(len(flat))
    width = .8 / len(a.methods)
    for j, m in enumerate(a.methods):
        off = (j - (len(a.methods) - 1) / 2) * width
        ph = [max(float(T[(T["sample"] == s) & (T.method == m)].possible_human.iloc[0]), FLOOR)
              if len(T[(T["sample"] == s) & (T.method == m)]) else FLOOR for _, s in flat]
        ch = [max(float(T[(T["sample"] == s) & (T.method == m)].confirmed_human.iloc[0]), FLOOR)
              if len(T[(T["sample"] == s) & (T.method == m)]) else FLOOR for _, s in flat]
        ax.vlines(xs + off, FLOOR, ph, color=COL.get(m, "#777"), lw=2.2, alpha=.55, zorder=2)
        ax.plot(xs + off, ph, "o", ms=6, color=COL.get(m, "#777"), mec="white", mew=.6,
                label=f"{m} — possible human", zorder=3)
        ax.plot(xs + off, ch, "_", ms=8, mew=2.2, color="#111", zorder=4,
                label="confirmed human" if j == 0 else None)
    ax.set_yscale("log"); ax.set_xticks(xs)
    ax.set_xticklabels([s for _, s in flat], rotation=38, ha="right", fontsize=8.5)
    ax.set_ylabel(f"reads released (Q{a.min_q:g})")
    ax.set_title("b   What each method releases, per sample", fontsize=11, loc="left")
    # chemistry blocks
    i = 0
    for g in order:
        n = len(by_group[g])
        ax.axvspan(i - .5, i + n - .5, color="#f4f4f4" if order.index(g) % 2 else "#ffffff", zorder=0)
        ax.annotate(g, (i + n / 2 - .5, ax.get_ylim()[1]), fontsize=9, color="#444",
                    ha="center", va="top", xytext=(0, -4), textcoords="offset points")
        i += n
    ax.axhline(FLOOR, color="#bbb", lw=.8, ls=":")
    ax.annotate("released none", (len(flat) - .4, FLOOR * 1.12), fontsize=7, color="#888", ha="right")
    ax.legend(frameon=False, fontsize=7.8, ncol=5, loc="upper left",
              bbox_to_anchor=(.0, -.30), handletextpad=.4, columnspacing=1.4)
    ax.grid(alpha=.2, lw=.5, axis="y"); ax.spines[["top", "right"]].set_visible(False)

    # ---- c: pooled rates with Wilson intervals ----------------------
    ax = fig.add_subplot(gs[1, 0])
    labels, ypos = [], []
    y = 0
    for g in order:
        for m in a.methods:
            sub = T[(T.group == g) & (T.method == m)]
            if not len(sub):
                continue
            k_ph, k_ch = int(sub.possible_human.sum()), int(sub.confirmed_human.sum())
            n = int(sub.input_reads.sum())
            for k, mark, lab in [(k_ph, "o", "possible"), (k_ch, "|", "confirmed")]:
                pr, lo, hi = wilson(k, n)
                ax.plot([lo * 1e6, hi * 1e6], [y, y], "-", color=COL.get(m, "#777"), lw=1.6, alpha=.6)
                ax.plot(pr * 1e6, y, mark, ms=7 if mark == "o" else 9,
                        mew=2 if mark == "|" else .6,
                        color=COL.get(m, "#777") if mark == "o" else "#111",
                        mec="white", zorder=4)
            labels.append(f"{g}  {m}"); ypos.append(y); y += 1
        y += .6
    ax.set_yticks(ypos); ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xscale("symlog", linthresh=.1)
    ax.set_xlim(left=0)
    ax.set_xlabel("possible-human reads per million input reads (Wilson 95%)")
    ax.set_title("c   Pooled rates", fontsize=11, loc="left")
    ax.grid(alpha=.2, lw=.5, axis="x"); ax.spines[["top", "right"]].set_visible(False)

    # ---- d: what is released that is genuinely non-human ------------
    ax = fig.add_subplot(gs[1, 1])
    for j, m in enumerate(a.methods):
        sub = T[T.method == m]
        if not len(sub):
            continue
        rel = int(sub.released.sum())
        parts = [int(sub.non_human.sum()), int(sub.not_assessed.sum()), int(sub.possible_human.sum())]
        left = 0
        for v, c, lab in zip(parts, ["#2e7d32", "#bbb", "#c2410c"],
                             ["non-human (incl. EBV)", "not assessed", "possible human"]):
            ax.barh(j, v / rel * 100 if rel else 0, left=left, color=c, height=.62,
                    label=lab if j == 0 else None)
            left += v / rel * 100 if rel else 0
        ax.annotate(f"{rel:,} released", (101, j), fontsize=7.5, color="#555", va="center")
    ax.set_yticks(range(len(a.methods))); ax.set_yticklabels(a.methods, fontsize=9)
    ax.invert_yaxis(); ax.set_xlim(0, 118); ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("% of released reads")
    ax.set_title("d   The categories reward correct calls too", fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=7.3, loc="upper left", bbox_to_anchor=(.0, -.22), ncol=3,
              handletextpad=.4, columnspacing=1.0)
    ax.spines[["top", "right", "left"]].set_visible(False)

    fig.text(.006, .004,
             f"Possible human = strong human + weak human + cannot exclude (upper bound); confirmed "
             f"human = strong human (lower bound). Q{a.min_q:g} / {a.min_length} bp, applied to every "
             f"method. Panel a, the evaluation design, is a schematic and is not drawn here.",
             fontsize=7, color="#555")
    fig.savefig(a.out, dpi=165, bbox_inches="tight")
    print(f"wrote {a.out}")

    print(f"\n{'group':<9}{'method':<18}{'released':>10}{'possible':>10}{'confirmed':>11}{'per M':>9}")
    for g in order:
        for m in a.methods:
            sub = T[(T.group == g) & (T.method == m)]
            if not len(sub):
                continue
            n = int(sub.input_reads.sum())
            print(f"{g:<9}{m:<18}{int(sub.released.sum()):>10,}{int(sub.possible_human.sum()):>10,}"
                  f"{int(sub.confirmed_human.sum()):>11,}{sub.possible_human.sum()/n*1e6:>9.2f}")


if __name__ == "__main__":
    main()
