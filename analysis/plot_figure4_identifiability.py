#!/usr/bin/env python3
"""Figure 4: how identifying the released residue is.

Two panels, answering the two separate questions a privacy claim has to close.

a. DEPTH -- is any position covered deeply enough to genotype? Only the mitochondrion ever is,
   and only for deacon. Drawn as coverage along chrM: R9 2021 at Q10 (what survives the fair
   filter) solid, deacon's unfiltered R10 mitogenome dashed behind it to show what the quality
   filter removes.

b. EXTENT -- how much placeable human sequence is released? Nuclear aligned bases per sample,
   by method and chemistry, with an indicative band for the number of variant sites identification
   is usually said to need.

The mitochondrion is excluded from b and carried by a: it is one non-recombining haplotype, a
single marker, and counting its bases alongside nuclear bases would overstate what it contributes.
"""
import argparse, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_common as pc
from chemistry_groups import chemistry_groups, ordered


def count_sites(variants, intervals, min_af, ld_bp=10000):
    """Common variant positions each sample's residue spans, and how many are independent.

    Two numbers, because the raw count is not the identifiable one. In this residue a single 65 bp
    read spanned 38 listed variants, 14 of them common, at near-consecutive positions: one
    hypervariable locus, whose sites are in complete linkage, not 14 independent markers. Marker
    bands in the forensic literature count *independent* loci, so sites within ld_bp of each other
    are collapsed to one. Without genotypes we cannot compute r2, so distance is the honest proxy
    and ld_bp is deliberately generous.

    Replaces the bases/1200 rule of thumb. Only variants at or above min_af on either allele are
    counted: 1000G lists everything down to singletons, and counting all of them would inflate the
    figure by an order of magnitude against a band that never meant them.
    """
    V = pd.read_csv(variants, sep="\t", header=None, names=["chrom", "pos", "af"])
    af = pd.to_numeric(V.af.astype(str).str.split(",").str[0], errors="coerce")
    maf = np.minimum(af, 1 - af)
    V = V[maf >= min_af]
    print(f"  {len(V):,} variants at MAF >= {min_af} (of {len(af):,} listed)")
    pos = {c: np.sort(sub.pos.values) for c, sub in V.groupby("chrom")}
    I = pd.read_csv(intervals, sep="\t")
    out = {}
    for (smp, m), sub in I.groupby(["sample", "method"]):
        # distinct positions, not a sum over reads: two reads that overlap span one site between
        # them, and counting it twice would inflate exactly the samples with the deepest residue
        seen = set()
        for c, a, b in zip(sub.chrom, sub.start, sub.end):
            p = pos.get(c)
            if p is None:
                continue
            lo = np.searchsorted(p, a, "left")
            hi = np.searchsorted(p, b, "right")
            seen.update((c, int(v)) for v in p[lo:hi])
        # independent loci: sites closer than ld_bp sit in one LD block and count once
        loci = 0
        for c in {c for c, _ in seen}:
            ps = sorted(v for cc, v in seen if cc == c)
            loci += 1 + sum(1 for i in range(1, len(ps)) if ps[i] - ps[i - 1] > ld_bp)
        out[(smp, m)] = (len(seen), loci)
    return out

POSSIBLE_HUMAN = ["strong_human", "weak_human", "cannot_exclude"]
CHRM_LEN = 16569
COL = {"charon": "#1b3a6b", "deacon": "#c2410c", "nohuman": "#2e7d32"}
# rCRS coordinates; the two genes that carry deacon's mitochondrial residue.
GENES = [("16S", 1671, 3229), ("CYB", 14747, 15887)]

N = lambda d, c: pd.to_numeric(d[c], errors="coerce")


def residue(outdir, sample, method, min_q, min_len):
    """Possible-human reads a method released, above the quality and length floor."""
    k = pc.categorised_kept(outdir, sample, method)
    if k is None:
        return None
    k = k[(pc.snum(k, "read_mean_q") >= min_q) & (pc.snum(k, "read_length") >= min_len)]
    return k[k.category.isin(POSSIBLE_HUMAN)]


def is_chrm(k):
    return k.ref_name.astype(str).str.contains("chrM|MT", na=False, regex=True)


def chrm_coverage(k):
    """Per-base coverage of the mitochondrion from the reads' alignment intervals."""
    cov = np.zeros(CHRM_LEN + 1, dtype=int)
    mt = k[is_chrm(k)].dropna(subset=["ref_start", "ref_end"])
    for a, b in zip(N(mt, "ref_start"), N(mt, "ref_end")):
        if np.isnan(a) or np.isnan(b):
            continue
        a, b = int(max(0, a)), int(min(CHRM_LEN, b))
        if b > a:
            cov[a:b] += 1
    return cov


def nuclear_bases(k):
    """Aligned bases released outside the mitochondrion. All of them, repeats included:
    restricting to unique sequence understates the residue, which is the wrong direction
    for a safety claim."""
    n = k[~is_chrm(k)].dropna(subset=["ref_start", "ref_end"])
    if not len(n):
        return 0
    return int((N(n, "ref_end") - N(n, "ref_start")).clip(lower=0).sum())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", required=True, help="evaluation run directory for one read type")
    p.add_argument("--manifest", default="../manifests/human_nanopore.csv",
                   help="gives each sample's chemistry group")
    p.add_argument("--samples", nargs="+")
    p.add_argument("--methods", nargs="+", default=["charon", "deacon", "nohuman"])
    p.add_argument("--min_q", type=float, default=10.0, help="the fair filter, applied to every method")
    p.add_argument("--unfiltered_q", type=float, default=7.0, help="the contrast drawn behind panel a")
    p.add_argument("--min_length", type=int, default=140)
    p.add_argument("--variants", help="1000G variant positions (chrom, pos, AF) over the residue; "
                                      "with --intervals this replaces the bp_per_site estimate")
    p.add_argument("--intervals", help="per-read intervals with sample and method columns")
    p.add_argument("--ld_bp", type=float, default=10000,
                   help="sites closer than this count as one independent locus")
    p.add_argument("--min_af", type=float, default=0.05,
                   help="minor-allele frequency floor for a site to count as common")
    p.add_argument("--bp_per_site", type=float, default=1200.0,
                   help="bases per variant site, for panel b's right-hand axis. An order-of-magnitude "
                        "aid only: replace with counted sites from a population frequency VCF when available.")
    p.add_argument("--band", type=float, nargs=2, default=[30, 80],
                   help="indicative number of independent markers associated with identification")
    p.add_argument("-o", "--out", default="figure4_identifiability.png")
    p.add_argument("--table")
    a = p.parse_args()

    groups = chemistry_groups(a.manifest)
    samples = a.samples or [s for s in pc.discover_samples(a.outdir) if s != "ont" and s in groups]
    by_group = ordered(groups, samples)
    order = [g for g in ["R10", "R9 2022", "R9 2021"] if by_group.get(g)]

    # ---- gather ------------------------------------------------------
    cov_fair, cov_loose, rows = {}, {}, []
    for m in a.methods:
        cov_fair[m] = {g: np.zeros(CHRM_LEN + 1, dtype=int) for g in order}
        cov_loose[m] = {g: np.zeros(CHRM_LEN + 1, dtype=int) for g in order}
        for g in order:
            for s in by_group[g]:
                kf = residue(a.outdir, s, m, a.min_q, a.min_length)
                kl = residue(a.outdir, s, m, a.unfiltered_q, a.min_length)
                if kf is None:
                    continue
                cov_fair[m][g] += chrm_coverage(kf)
                cov_loose[m][g] += chrm_coverage(kl)
                rows.append(dict(sample=s, group=g, method=m,
                                 nuclear_bases=nuclear_bases(kf),
                                 nuclear_bases_loose=nuclear_bases(kl),
                                 chrm_reads=int(is_chrm(kf).sum()),
                                 chrm_max_depth=int(chrm_coverage(kf).max())))
    T = pd.DataFrame(rows)
    if a.table:
        T.to_csv(a.table, sep="\t", index=False)
        print(f"wrote {a.table}  ({len(T)} rows)")

    # ---- figure ------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.5), gridspec_kw=dict(width_ratios=[1.35, 1]))

    # panel a: mitochondrial coverage
    ax = axes[0]
    fair_group = "R9 2021" if "R9 2021" in order else order[0]
    for _name, g0, g1 in GENES:
        ax.axvspan(g0, g1, color="#e8e8e8", zorder=0)
    for m in a.methods:
        c = cov_fair[m][fair_group]
        if c.max() > 0:
            ax.plot(np.arange(CHRM_LEN + 1), c, color=COL.get(m, "#555"), lw=1.3,
                    label=f"{m}, {fair_group} at Q{a.min_q:g}", zorder=3)
    loose = cov_loose.get("deacon", {}).get("R10")
    if loose is not None and loose.max() > 0:
        ax.plot(np.arange(CHRM_LEN + 1), loose, color=COL["deacon"], lw=1.1, ls="--", alpha=.75,
                label=f"deacon, R10 at Q{a.unfiltered_q:g} (removed by Q{a.min_q:g})", zorder=2)
    ax.axhline(5, color="#b00", lw=.9, ls=":", zorder=4)
    ax.annotate("5x, the depth a genotype needs", (CHRM_LEN * .99, 5.4), fontsize=7.5,
                color="#b00", ha="right")
    top = ax.get_ylim()[1]
    for name, g0, g1 in GENES:
        ax.annotate(name, ((g0 + g1) / 2, top * .015), fontsize=8, color="#555",
                    ha="center", va="bottom")
    ax.set_xlim(0, CHRM_LEN); ax.set_xlabel("position on the mitochondrial genome (bp)")
    ax.set_ylabel("depth (reads)")
    ax.set_title("a   Depth: only the mitochondrion is ever genotypable",
                 fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    ax.grid(alpha=.2, lw=.5); ax.spines[["top", "right"]].set_visible(False)

    # panel b: nuclear extent
    ax = axes[1]
    sites = None
    if a.variants and a.intervals:
        print("Counting common variant sites the residue actually spans:")
        counted = count_sites(a.variants, a.intervals, a.min_af, a.ld_bp)
        T["variant_sites"] = [counted.get((r["sample"], r.method), (0, 0))[0] for _, r in T.iterrows()]
        T["independent_loci"] = [counted.get((r["sample"], r.method), (0, 0))[1] for _, r in T.iterrows()]
        sites = {k: v[1] for k, v in counted.items()}   # the figure plots the independent count
        if a.table:
            T.to_csv(a.table, sep="\t", index=False)
    FLOOR = 30.0 if sites is None else 0.5
    xs = {m: i for i, m in enumerate(a.methods)}
    MARK = {"R10": "o", "R9 2022": "^", "R9 2021": "s"}
    scale = 1.0 if sites is not None else a.bp_per_site
    ax.axhspan(a.band[0] * scale, a.band[1] * scale, color="#fde68a", alpha=.45, zorder=0)
    ax.annotate(f"{a.band[0]:g}-{a.band[1]:g} markers", (len(a.methods) - .5, a.band[1] * scale),
                fontsize=7.5, color="#92400e", ha="right", va="bottom")
    for g in order:
        for s in by_group[g]:
            for m in a.methods:
                r = T[(T["sample"] == s) & (T.method == m)]
                if not len(r):
                    continue
                raw = (float(sites.get((s, m), 0)) if sites is not None
                       else float(r.nuclear_bases.iloc[0]))
                v = max(raw, FLOOR)
                jit = (hash(s) % 13 - 6) / 42
                ax.plot(xs[m] + jit, v, MARK[g], ms=6, mfc=COL.get(m, "#555"),
                        mec="white", mew=.7, alpha=.9,
                        label=g if (m == a.methods[0] and s == by_group[g][0]) else None, zorder=3)
    ax.set_yscale("log"); ax.set_xticks(range(len(a.methods))); ax.set_xticklabels(a.methods)
    if sites is not None:
        ax.set_ylabel(f"independent common loci spanned (MAF >= {a.min_af:g})")
        # no second axis here: bases per locus is not a constant (it runs ~520 bp for deacon's
        # scattered residue and ~45 bp for a read sitting on a hypervariable cluster), so any
        # fixed conversion would be a fiction. Bases are in the table instead.
    else:
        ax.set_ylabel(f"nuclear bases released per sample (Q{a.min_q:g})")
        sec = ax.secondary_yaxis("right", functions=(lambda y: y / a.bp_per_site,
                                                     lambda y: y * a.bp_per_site))
        sec.set_ylabel(f"approx. variant sites spanned (1 per {a.bp_per_site:g} bp)", fontsize=8.5)
    ax.set_title("b   Extent: how much placeable human sequence gets out",
                 fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper left", title="chemistry", title_fontsize=8)
    ax.grid(alpha=.2, lw=.5, axis="y"); ax.spines[["top", "left"]].set_visible(False)
    ax.annotate("floor = spanned none" if sites is not None else "floor = released nothing",
                (-.42, FLOOR * 1.08), fontsize=7, color="#777")

    foot = ("Possible human = strong human + weak human + cannot exclude. Panel b counts every "
            "aligned base, repeats included, and excludes the mitochondrion, which panel a carries.\n"
            "Loci are 1000G CHM13 positions at MAF >= {maf:g} that the residue spans, collapsed "
            "within {ld:g} kb: sites that close sit in one LD block and are not independent "
            "evidence.\nThe band is orientation from the literature, not a threshold: crossing it "
            "is not identification.").format(maf=a.min_af, ld=a.ld_bp / 1000)
    fig.text(.005, .004, foot, fontsize=6.8, color="#555", va="bottom", linespacing=1.6)
    fig.tight_layout(rect=[0, .105, 1, 1])
    fig.savefig(a.out, dpi=170)
    print(f"wrote {a.out}")

    for g in order:
        sub = T[T.group == g]
        if not len(sub):
            continue
        print(f"\n{g}:")
        for m in a.methods:
            r = sub[sub.method == m]
            if not len(r):
                continue
            print(f"  {m:<9} nuclear {int(r.nuclear_bases.min()):>9,} - {int(r.nuclear_bases.max()):>9,} bp"
                  f"   chrM reads {int(r.chrm_reads.sum()):>5}   max chrM depth {int(r.chrm_max_depth.max()):>3}x")


if __name__ == "__main__":
    main()
