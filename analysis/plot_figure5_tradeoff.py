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

N = lambda d, c: pd.to_numeric(d[c], errors="coerce")


def _diff(d):
    return N(d, "human_unique_prop") - N(d, "microbial_unique_prop")


# Each sweep is a score Charon already computes per read, plus the direction that makes releasing
# stricter. "keep" says which reads stay released at threshold t. All three start from Charon's own
# released set and can only remove from it: none can pull back a read Charon held, so every curve
# begins at the default and moves one way.
SWEEPS = {
    "confidence": dict(
        value=lambda d: N(d, "confidence"),
        keep=lambda v, t: v >= t,            # stricter as t rises
        label="confidence threshold",
        rising=True),
    "unique_prop_diff": dict(
        value=_diff,
        keep=lambda v, t: v <= t,            # stricter as t falls
        label="max human \u2212 microbial unique k-mer proportion",
        rising=False),
    "p_human": dict(
        value=lambda d: N(d, "p_human"),
        keep=lambda v, t: v <= t,            # stricter as t falls
        label="max p(human)",
        rising=False),
}


def sweep_grid(values, n=160, rising=True):
    """Thresholds spanning the data, sampled on quantiles so the curve is evenly populated."""
    v = pd.concat(values).dropna()
    qs = np.unique(np.quantile(v, np.linspace(0, 1, n)))
    return qs if rising else qs[::-1]


def hall_truth(path, human_prefixes=None, human_label="human"):
    """Truth for one Hall dataset: read2truth (a label column) or Badread headers (an accession)."""
    if path.endswith(".headers"):
        human, allr = set(), set()
        with open(path) as fh:
            for line in fh:
                q = line.split()
                if len(q) < 2:
                    continue
                rid = q[0][1:] if q[0].startswith("@") else q[0]
                allr.add(rid)
                if q[1].split(",")[0].startswith(human_prefixes):
                    human.add(rid)
        return human, allr
    t = pd.read_csv(path, sep="\t", header=None, names=["read_id", "label"], dtype=str)
    return set(t[t.label == human_label].read_id), set(t.read_id)


def _released(rundir, dataset, method, min_q, min_len):
    f = os.path.join(rundir, dataset, f"{dataset}_{method}_leaks.csv.gz")
    if not os.path.exists(f):
        return None
    k = pd.read_csv(f, compression="gzip", low_memory=False)
    k["read_id"] = k.read_id.astype(str)
    q = pd.to_numeric(k.read_mean_q, errors="coerce")
    ln = pd.to_numeric(k.read_length, errors="coerce")
    return k[(q >= min_q) & (ln >= min_len)]


def hall_recall(rundir, dataset, truth, thresholds, min_q, min_len, sweep="confidence"):
    """Microbial reads Charon retains at each confidence threshold, as a fraction of the truth.

    Swept from the leak table's own per-read scores, so the sweep and the plotted point come from
    one run rather than from a separate parameter sweep.
    """
    human, allr = truth
    nm = len(allr) - len(human)
    k = _released(rundir, dataset, "charon", min_q, min_len)
    mic = k[~k.read_id.isin(human)]
    spec = SWEEPS[sweep]
    v = spec["value"](mic)
    kept = np.array([int(spec["keep"](v, t).sum()) for t in thresholds])
    print(f"  charon: {len(k):,} released at Q{min_q:g}, {len(mic):,} of them truly microbial "
          f"({nm:,} in truth)")
    return kept / nm


def comparator_recall(rundir, dataset, truth, methods, min_q, min_len):
    """The comparators run at one setting each, so each is a single point."""
    human, allr = truth
    nm = len(allr) - len(human)
    out = {}
    for m in methods:
        k = _released(rundir, dataset, m, min_q, min_len)
        if k is None:
            print(f"  (no {m} output)")
            continue
        mk = int((~k.read_id.isin(human)).sum())
        out[m] = mk / nm
        print(f"  {m:<18}{out[m]*100:>9.3f}% microbial retained   "
              f"({int(k.read_id.isin(human).sum())} human leaked)")
    return out


def hprc_leaks(outdir, manifest, samples, thresholds, min_q, min_len, method="charon",
               sweep="confidence"):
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
        spec = SWEEPS[sweep]
        try:
            v = spec["value"](k)
            n = np.array([int(spec["keep"](v, t).sum()) for t in thresholds])
        except KeyError:
            # the comparators compute no score of their own: one setting, one count
            n = np.full(len(thresholds), len(k), dtype=int)
        num[g] = num.get(g, np.zeros_like(thresholds)) + n
        if method == "charon":
            print(f"  {s:<9}{g:<9}{total:>10,} reads   {len(k):>4} possible human")
    return num, den


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", required=True, help="HPRC evaluation run directory for one read type")
    p.add_argument("--hall", required=True, help="Hall run directory, e.g. evaluation/hall_v120 "
                                                 "(metagenome.headers, charon_results.tsv)")
    p.add_argument("--manifest", default="../manifests/human_nanopore.csv")
    p.add_argument("--samples", nargs="+")
    p.add_argument("--min_q", type=float, default=10.0)
    p.add_argument("--min_length", type=int, default=140)
    p.add_argument("--sweep", default="confidence", choices=sorted(SWEEPS),
                   help="which per-read score to tighten along. confidence is Charon's own dial; "
                        "the other two show whether the same trade appears in the raw k-mer "
                        "evidence rather than only in the score built from it.")
    p.add_argument("--default_threshold", type=int, default=7, help="Charon's calling threshold")
    p.add_argument("--max_threshold", type=int, default=255)
    p.add_argument("--human_prefixes", nargs="+", default=list(HUMAN_PREFIXES),
                   help="accession prefixes that are human in the Hall truth set")
    p.add_argument("--comparators", nargs="+", default=["deacon", "deacon_sensitive", "nohuman"])
    p.add_argument("--hall_dataset", default="artificial_ont",
                   help="which Hall dataset to score on. The artificial (real sequencing) set is "
                        "the one that separates the methods; the simulated set puts every method "
                        "above 99.7%% and decides nothing.")
    p.add_argument("--hall_truth", required=True,
                   help="read2truth tsv for the artificial set, or metagenome.headers for the "
                        "simulated one")
    p.add_argument("--groups", nargs="+", default=["R9 2021", "R10"],
                   help="chemistry groups to draw, one panel each")
    p.add_argument("--xmin", type=float, default=99.5,
                   help="left edge of the retained-reads axis; every method sits above it")
    p.add_argument("-o", "--out", default="figure5_tradeoff.png")
    p.add_argument("--table")
    a = p.parse_args()

    truth = hall_truth(a.hall_truth, tuple(a.human_prefixes))
    spec = SWEEPS[a.sweep]
    if a.sweep == "confidence":
        ts = np.arange(a.default_threshold, a.max_threshold + 1)
    else:
        src = _released(a.hall, a.hall_dataset, "charon", a.min_q, a.min_length)
        ts = sweep_grid([spec["value"](src)], rising=spec["rising"])
    print(f"Hall {a.hall_dataset}, Charon swept along {a.sweep} at Q{a.min_q:g}/{a.min_length}:")
    recall = hall_recall(a.hall, a.hall_dataset, truth, ts, a.min_q, a.min_length, a.sweep)
    num, den = hprc_leaks(a.outdir, a.manifest, a.samples, ts, a.min_q, a.min_length,
                          sweep=a.sweep)

    print("Comparators, same reads, same truth, same filter:")
    comp_recall = comparator_recall(a.hall, a.hall_dataset, truth, a.comparators,
                                    a.min_q, a.min_length)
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
                             hall_dataset=a.hall_dataset, hall_microbial_recall=recall[i]))
    for m, r in comp_recall.items():
        for g, (n, d) in comp_leaks[m].items():
            rows.append(dict(method=m, setting="default", group=g, leaks=int(n), reads=d,
                             leaks_per_million=n / d * 1e6 if d else 0,
                             hall_dataset=a.hall_dataset, hall_microbial_recall=r))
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
        placed = [(recall[0], y[0])]   # charon included: comparator labels must clear it too
        for m, r in comp_recall.items():
            n, d = comp_leaks[m].get(g, (0, 0))
            if not d:
                continue
            v = max(n / d * 1e6, FLOOR)
            ax.plot(r * 100, v, "D", ms=8, color=MCOL.get(m, "#777"),
                    mec="white", mew=1.2, zorder=5)
            clash = sum(1 for pr, pv in placed
                        if abs(pr - r) < .004 and abs(np.log10(pv) - np.log10(v)) < .3)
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
    fig.suptitle(f"What each method releases, against what it keeps"
                 + ("" if a.sweep == "confidence" else f"  (swept along {a.sweep})"), fontsize=12.5,
                 x=.008, ha="left", y=.985)
    fig.text(.008, .022,
             f"Charon's line tightens along {spec['label']}; the comparators compute no such score "
             f"of their own, so each is a single point.",
             fontsize=6.9, color="#555")
    fig.text(.008, .006,
             f"x is Hall {a.hall_dataset.replace('_', ' ')} against its truth; y is HPRC. Both are "
             f"measured at Q{a.min_q:g}/{a.min_length}, on different data, joined only by the method. "
             f"x is cut at {a.xmin:g}%.",
             fontsize=6.9, color="#555")
    fig.tight_layout(rect=[0, .075, 1, .955])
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
