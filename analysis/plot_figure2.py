#!/usr/bin/env python3
"""Paper Figure 2: Charon's per-read scores, and where the released human reads sit.

Four panels, all HPRC (no Hall; the leak-versus-microbial-loss curve lives in Fig. 5):

  a  confidence by what Charon did. Three rows: released (microbial call), drawn as a split violin with
     possible human above the baseline and the rest below; removed (host call); uncalled (held back).
     Each violin carries p25-p75, the median and p99.
  b  released reads by the five categories: confidence against microbial-unique share, with the
     low-complexity guard's microbial-unique threshold drawn.
  c  the unique-share plane for every scored read: host-unique against microbial-unique, with the two
     calling thresholds and y = x.
  d  confidence against mean read quality, with the quality filter and the calling threshold.

Two palettes, deliberately disjoint (see the paper notes): panels a, c and d colour reads by what
Charon decided; panel b colours them by what the evidence says. No colour carries both meanings.

Vocabulary: "host" for everything Charon does (host-unique share, host call); "human" for the
evidence categories, which are five_categories.py's, not a proxy.

  analysis/plot_figure2.py --outdir results --scores_glob 'results/*/*_charon.out' -o figure2.svg

Panels a, c and d need every read Charon saw, not only the kept ones, so they read either the
per-sample <sample>_charon_scores tables (--outdir) or Charon's own report (--scores_glob).
"""
import argparse
import glob as globmod
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_common as pc
import five_categories as fc

# what Charon did (panels a, c, d)
OUTCOME = {"released_possible_human": "#c0392b", "released_other": "#2c6fad",
           "removed": "#8e9aa6", "uncalled": "#e8b84b", "filtered": "#dcdcdc"}
# what the evidence says (panel b) - purple for human-ish, teal for not; shares nothing with OUTCOME
CATEGORY = {"strong_human": "#6a1b9a", "weak_human": "#9c4dcc", "cannot_exclude": "#c9a0dc",
            "weak_non_human": "#26a69a", "strong_non_human": "#00695c"}
CAT_LABEL = {"strong_human": "strong human", "weak_human": "weak human",
             "cannot_exclude": "cannot exclude human", "weak_non_human": "weak non-human",
             "strong_non_human": "strong non-human"}
POSSIBLE_HUMAN = ["strong_human", "weak_human", "cannot_exclude"]

CONF_CAP = 255.0
MAX_POINTS = 20000   # drawn points per panel; dense classes are saturated well below this and a
                     # vector figure with more than ~20k markers is slow to open (paper notes, 2026-12-15)


def tconf(v):
    """Confidence on a log-spaced axis. Three of the four classes sit below 15, so a linear axis
    collapses them into one bar; log-spacing separates them without distorting the 255 ceiling."""
    return np.log1p(np.clip(np.asarray(v, float), 0, CONF_CAP)) / np.log1p(CONF_CAP)


def tshare(v, eps=0.004):
    """Unique shares on a log-like axis that still shows 0. The calling thresholds are at 0.04 and
    0.07, so a linear axis squashes every decision against the origin."""
    v = np.clip(np.asarray(v, float), 0, 1)
    return np.log10(1 + v / eps) / np.log10(1 + 1 / eps)


def density(values, grid, bw=0.03):
    """Gaussian KDE on the already-transformed axis, reflected at both ends.

    Reflection matters: Charon's confidence has a hard floor at the calling threshold and a hard cap
    at 255, and an unreflected kernel smears both away - the ceiling spike simply disappears."""
    t = np.asarray(values, float)
    t = np.concatenate([t, -t, 2 - t])
    if len(t) > 300_000:
        t = np.random.default_rng(0).choice(t, 300_000, replace=False)
    out = np.zeros_like(grid)
    for chunk in np.array_split(t, max(1, len(t) // 50_000)):
        out += np.exp(-0.5 * ((grid[:, None] - chunk[None, :]) / bw) ** 2).sum(1)
    return out / (out.max() or 1)


def thin(df, n=None, seed=0):
    n = MAX_POINTS if n is None else n
    return df if len(df) <= n else df.sample(n, random_state=seed)


def load_scores(outdir, scores_glob, samples):
    """Every read Charon saw: its call, confidence, quality, compression and unique shares."""
    frames = []
    if scores_glob:
        for path in sorted(globmod.glob(scores_glob)):
            frames.append(parse_charon_report(path))
    else:
        for sample in samples:
            df = pc.load_kind(outdir, sample, "charon", ("scores", "calls"))
            if df is not None:
                df["sample_id"] = sample
                frames.append(df)
    if not frames:
        return None
    return pd.concat(frames, ignore_index=True)


def _num(text):
    """Charon writes NA for scores a read never got, e.g. a read filtered before it was scored."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return np.nan


def parse_charon_report(path):
    """Charon's own <sample>_charon.out, as a fallback when the pipeline's scores table is absent."""
    rows = []
    with open(path) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            rec = {"status": parts[0], "read_id": parts[1], "classification": parts[2],
                   "length": _num(parts[3]), "mean_quality": _num(parts[5]),
                   "confidence": _num(parts[6]), "compression": _num(parts[7])}
            # the per-category scores share one tab-separated field, space-separated within it:
            #   "microbial:<hits>:<prop>:<unique_prop>:<prob> human:<hits>:<prop>:<unique_prop>:<prob>"
            # a filtered read carries "filter:<reason>" here instead, which has too few parts to match
            for field in " ".join(parts[8:]).split():
                if ":" not in field:
                    continue
                name, _, rest = field.partition(":")
                bits = rest.split(":")   # <hits>:<prop>:<unique_prop>:<prob>
                if len(bits) >= 4:
                    prefix = "microbial" if name.startswith("micro") else "human"
                    rec[f"{prefix}_unique_prop"] = _num(bits[2])
            rows.append(rec)
    out = pd.DataFrame(rows)
    out["sample_id"] = os.path.basename(path).split("_charon")[0]
    return out


def outcome_of(scores):
    """What Charon did with each read, in the paper's own words."""
    status = scores["status"].astype(str)
    call = scores["classification"].astype(str)
    out = pd.Series("filtered", index=scores.index)
    out[(status == "C") & (call == "human")] = "removed"
    out[(status == "C") & (call == "microbial")] = "released"
    out[status == "U"] = "uncalled"
    return out


def panel_a(ax, scores, kept):
    """Split violins: confidence by what Charon did.

    Drawn vertically, with confidence on the y axis (user, 2026-12-15). Confidence is the y axis in
    panels b and d too, and microbial-unique share is the x axis in b and c, so no quantity changes
    sides between panels and nothing has to be mentally reflected to compare them."""
    outcome = outcome_of(scores)
    possible = set(kept.loc[kept["category"].isin(POSSIBLE_HUMAN), "read_id"])
    released = scores[outcome == "released"]
    is_ph = released["read_id"].isin(possible)
    counts = {}
    columns = [("released\n(microbial call)", None, None),
               ("removed\n(host call)", scores.loc[outcome == "removed", "confidence"], OUTCOME["removed"]),
               ("uncalled\n(held back)", scores.loc[outcome == "uncalled", "confidence"], OUTCOME["uncalled"])]
    halves = [(released.loc[is_ph, "confidence"], OUTCOME["released_possible_human"], False, "possible human"),
              (released.loc[~is_ph, "confidence"], OUTCOME["released_other"], True, "not shown to be human")]

    grid = np.linspace(0, 1, 240)
    half_w = 0.34          # violin half-width, in column units
    step = 1.0             # column spacing; half_w must stay below step/2 or neighbours overlap
    for col, (name, values, colour) in enumerate(columns):
        base = col * step
        ax.axvline(base, color="#d8d8d8", lw=0.8, zorder=1)
        pairs = halves if values is None else [(values, colour, True, f"n={len(values):,}"),
                                               (values, colour, False, None)]
        for vals, shade, right, label in pairs:
            vals = np.asarray(vals, float)
            if not len(vals):
                continue
            dens = density(tconf(vals), grid) * half_w * (1 if right else -1)
            ax.fill_betweenx(grid, base, base + dens, color=shade, alpha=0.55, lw=1.1,
                             edgecolor=shade, zorder=2)
            if label is not None:
                mark_quantiles(ax, vals, base, right)
                counts[name] = counts.get(name, 0) + len(vals)

    # the two halves of the released column are named in the legend, not above the violins, where
    # the labels ran into each other and into the figure title
    handles = [Patch(facecolor=colour, alpha=0.55, edgecolor=colour, label=text)
               for text, colour in [("released: possible human", OUTCOME["released_possible_human"]),
                                    ("released: not shown to be human", OUTCOME["released_other"])]]
    ax.legend(handles=handles, fontsize=7, frameon=False, loc="upper left", handlelength=1.2,
              handletextpad=0.5, borderpad=0.2)
    ax.set_xticks([c * step for c in range(len(columns))])
    ax.set_xticklabels([f"{name}\nn = {counts.get(name, 0):,}" for name, _, _ in columns], fontsize=8.5)
    ax.set_xlim(-half_w - 0.22, (len(columns) - 1) * step + half_w + 0.22)
    set_conf_axis_y(ax)
    ax.set_title("a   confidence by what Charon did", loc="left", fontsize=10, fontweight="600")


def mark_quantiles(ax, values, base, right):
    """p25-p75 bar, median and p99, drawn alongside a vertical violin."""
    q25, q50, q75, q99 = np.percentile(values, [25, 50, 75, 99])
    x = base + (0.055 if right else -0.055)
    ax.plot([x, x], tconf([q25, q75]), color="#222", lw=2.4, solid_capstyle="round", alpha=0.8, zorder=4)
    ax.plot([x], tconf([q50]), "o", ms=4, mfc="#fff", mec="#222", mew=1.1, zorder=5)
    tick = 0.04 if right else -0.04
    ax.plot([x - tick, x + tick], tconf([q99, q99]), color="#222", lw=1.0, alpha=0.7, zorder=4)


def set_conf_axis(ax):
    ticks = [0, 1, 2, 5, 10, 20, 50, 100, 255]
    ax.set_xticks(tconf(ticks))
    ax.set_xticklabels([str(t) for t in ticks])
    ax.set_xlim(0, 1)


def panel_b(ax, kept):
    """Released reads by the five categories: confidence against microbial-unique share."""
    for name, colour in CATEGORY.items():
        sub = kept[kept["category"] == name]
        if sub.empty:
            continue
        sub = thin(sub)
        ax.scatter(tshare(pc.snum(sub, "microbial_unique_prop")), tconf(sub["confidence"]),
                   s=4, c=colour, alpha=0.30 if len(sub) > 2000 else 0.85, lw=0,
                   label=f"{CAT_LABEL[name]} (n={len(kept[kept['category'] == name]):,})")
    guard = pc.DEFAULTS["guard_microbial_unique"]
    ax.axvline(tshare([guard])[0], color="#555", ls="--", lw=1)
    ax.text(tshare([guard])[0] + 0.01, 0.02, f"guard {guard:g}", fontsize=7.5, color="#555")
    share_axis(ax, "microbial-unique share")
    set_conf_axis_y(ax)
    missing = [CAT_LABEL[name] for name in CATEGORY if not (kept["category"] == name).any()]
    if missing:
        ax.text(0.02, 0.135, "no reads: " + ", ".join(missing), transform=ax.transAxes,
                fontsize=7, color="#555", style="italic")
    ax.legend(fontsize=7, frameon=False, loc="lower left", handletextpad=0.4)
    ax.set_title("b   released reads, by what the evidence says", loc="left", fontsize=10, fontweight="600")


def set_conf_axis_y(ax):
    ticks = [0, 1, 2, 5, 10, 20, 50, 100, 255]
    ax.set_yticks(tconf(ticks))
    ax.set_yticklabels([str(t) for t in ticks])
    ax.set_ylim(0, 1)
    ax.set_ylabel("Charon confidence (log-spaced)")


def share_axis(ax, label):
    ticks = [0, 0.01, 0.05, 0.2, 0.5, 1]
    ax.set_xticks(tshare(ticks))
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_xlim(0, 1)
    ax.set_xlabel(label)


def panel_c(ax, scores, kept, thresholds):
    """The unique-share plane: host-unique against microbial-unique, for every scored read."""
    outcome = outcome_of(scores)
    possible = set(kept.loc[kept["category"].isin(POSSIBLE_HUMAN), "read_id"])
    layers = [("filtered", scores[outcome == "filtered"], OUTCOME["filtered"]),
              ("removed (host call)", scores[outcome == "removed"], OUTCOME["removed"]),
              ("uncalled (held back)", scores[outcome == "uncalled"], OUTCOME["uncalled"]),
              ("released, not shown human", scores[(outcome == "released") & ~scores["read_id"].isin(possible)],
               OUTCOME["released_other"]),
              ("released, possible human", scores[(outcome == "released") & scores["read_id"].isin(possible)],
               OUTCOME["released_possible_human"])]
    for name, sub, colour in layers:
        if sub.empty:
            continue
        keep_all = name.endswith("possible human")        # never thin the class the paper is about
        drawn = sub if keep_all else thin(sub)
        ax.scatter(tshare(pc.snum(drawn, "microbial_unique_prop")),
                   tshare(pc.snum(drawn, "human_unique_prop")),
                   s=3.5, c=colour, alpha=0.5, lw=0, label=f"{name} (n={len(sub):,})")
    lo, diff = thresholds
    ax.axhline(tshare([lo])[0], color="#555", ls=":", lw=1)
    ax.text(0.01, tshare([lo])[0] + 0.012, f"host-unique {lo:g}", fontsize=7, color="#555")
    line = np.linspace(0, 1, 200)
    ax.plot(tshare(line), tshare(line), color="#999", lw=0.9, ls="--")
    ax.text(0.80, tshare([0.80])[0] + 0.015, "y = x", fontsize=7, color="#999")
    share_axis(ax, "microbial-unique share")
    ticks = [0, 0.01, 0.04, 0.07, 0.2, 0.5, 1]
    ax.set_yticks(tshare(ticks))
    ax.set_yticklabels([f"{t:g}" for t in ticks])
    ax.set_ylim(0, 1)
    ax.set_ylabel("host-unique share")
    ax.legend(fontsize=6.5, frameon=False, loc="lower left", handletextpad=0.4,
              bbox_to_anchor=(0.02, 0.02))
    ax.set_title("c   the unique-share plane", loc="left", fontsize=10, fontweight="600")


def panel_d(ax, scores, kept, min_qual, min_conf):
    """Confidence against mean read quality."""
    outcome = outcome_of(scores)
    possible = set(kept.loc[kept["category"].isin(POSSIBLE_HUMAN), "read_id"])
    layers = [("removed (host call)", scores[outcome == "removed"], OUTCOME["removed"]),
              ("uncalled (held back)", scores[outcome == "uncalled"], OUTCOME["uncalled"]),
              ("released, not shown human", scores[(outcome == "released") & ~scores["read_id"].isin(possible)],
               OUTCOME["released_other"]),
              ("released, possible human", scores[(outcome == "released") & scores["read_id"].isin(possible)],
               OUTCOME["released_possible_human"])]
    for name, sub, colour in layers:
        if sub.empty:
            continue
        drawn = sub if name.endswith("possible human") else thin(sub)
        ax.scatter(drawn["mean_quality"], tconf(drawn["confidence"]), s=3.5, c=colour, alpha=0.5, lw=0,
                   label=f"{name} (n={len(sub):,})")
    ax.axvline(min_qual, color="#555", ls="--", lw=1)
    ax.text(min_qual + 0.2, 0.02, f"Q{min_qual:g} filter", fontsize=7.5, color="#555")
    ax.axhline(tconf([min_conf])[0], color="#555", ls=":", lw=1)
    ax.text(0.02, tconf([min_conf])[0] + 0.012, f"calling threshold {min_conf:g}", fontsize=7,
            color="#555", ha="left", transform=ax.get_yaxis_transform(which="grid"))
    ax.set_xlabel("mean read quality (Phred)")
    set_conf_axis_y(ax)
    ax.legend(fontsize=6.5, frameon=False, loc="lower right", handletextpad=0.4)
    ax.set_title("d   confidence against read quality", loc="left", fontsize=10, fontweight="600")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="results", help="evaluation run directory (per-sample tables)")
    ap.add_argument("--samples", nargs="+", default=None, help="default: every sample found in --outdir")
    ap.add_argument("--scores_glob", default=None,
                    help="Charon's own *_charon.out files, if the pipeline's scores tables are absent")
    ap.add_argument("--charon_confidence", type=float, default=pc.DEFAULTS["charon_confidence"])
    ap.add_argument("--host_unique_lo", type=float, default=0.04, help="host_unique_prop_lo_threshold")
    ap.add_argument("--min_proportion_difference", type=float, default=0.07)
    # --min_qual comes from add_category_args below (same filter, one flag)
    ap.add_argument("--max_points", type=int, default=MAX_POINTS,
                    help="drawn points per class; the class the paper is about is never thinned")
    pc.add_category_args(ap)
    ap.add_argument("-o", "--output", default="figure2.svg")
    a = ap.parse_args()

    globals()["MAX_POINTS"] = a.max_points
    samples = a.samples or pc.discover_samples(a.outdir)
    params = pc.category_params(a)

    kept = []
    for sample in samples:
        df = pc.categorised_kept(a.outdir, sample, "charon", params)
        if df is not None:
            df["sample_id"] = sample
            kept.append(df)
    if not kept:
        sys.exit(f"no charon tables found under {a.outdir}")
    kept = pd.concat(kept, ignore_index=True)

    scores = load_scores(a.outdir, a.scores_glob, samples)
    if scores is None:
        sys.exit("panels a, c and d need every read Charon saw: give --scores_glob or a run with "
                 "<sample>_charon_scores tables")

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 9.4))
    plt.subplots_adjust(hspace=0.33, wspace=0.26, left=0.075, right=0.985, top=0.945, bottom=0.07)
    panel_a(axes[0][0], scores, kept)
    panel_b(axes[0][1], kept)
    panel_c(axes[1][0], scores, kept, (a.host_unique_lo, a.min_proportion_difference))
    panel_d(axes[1][1], scores, kept, a.min_qual, a.charon_confidence)
    for ax in axes.ravel():
        ax.tick_params(labelsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.suptitle("Charon's per-read scores separate host from microbial reads, and the released "
                 "human reads sit on the boundary", x=0.075, ha="left", fontsize=12, fontweight="600")
    pc.ensure_dir(os.path.dirname(os.path.abspath(a.output)))
    fig.savefig(a.output, dpi=300)
    # count the samples that actually contributed, not the ones discovery offered: a run directory
    # can hold folders that are not samples
    print(f"wrote {a.output}: {len(kept):,} kept reads, {len(scores):,} scored reads, "
          f"{kept['sample_id'].nunique()} samples")


if __name__ == "__main__":
    main()
