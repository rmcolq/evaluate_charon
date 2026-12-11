#!/usr/bin/env python3
"""Identifying content of the human reads that remain (paper Fig. 4c-d; Methods 11).

For every read a method kept that passes the filter and is possible human (strong human, weak human, cannot exclude;
confirmed human = strong human alone), count what it carries of its donor's genome. Two sources, two jobs (paper
outline, Result 4, settled 2026-12-10):

A. Donor-distinguishing sites, from the donor's own HPRC assembly (the per-read measure). The pipeline writes
   <outdir>/<sample>/<sample>_donor_sites (paper-scores-pipeline; SITE_COLUMNS): one row per read kept by any method
   that is a BLAST candidate, aligned to T2T (and GRCh38) and to the donor's better haplotype; n_compared (bases
   aligned in both), n_ref_diff (read differs from the reference), n_donor_sites (differs from the reference and
   equals the donor) and the sites themselves, "chr:pos:ref>alt;...". Substitutions only. --coords picks T2T (default)
   or GRCh38 for the site counts.
B. Donor variants of the Minigraph-Cactus v2.1 GRCh38 graph VCF, with a population frequency, for the common/rare
   split (joined here). --donor_variants_dir holds one table per donor, <sample>.tsv or .tsv.gz, no header, columns
   chrom, pos, ref, alt, gt[, af]: the donor's biallelic SNVs with an alternative allele (see the PR text for the
   bcftools command; af from gnomAD or 1000G via bcftools annotate, or "." when unknown). A read's GRCh38 donor sites
   are matched to these by chrom:pos:ref>alt; contig names are compared without a "GRCh38#0#" or "GRCh38." prefix.

It is an upper bound on information present, not a re-identification: no matching is attempted. Below the cutoff a
non-reference base may be a basecall error, so per-band counts at low quality are inflated; the headline is taken
above the cutoff.

Outputs, in --results (band_type all, quality and length; --quality_bands, --length_bands):
  identifying_per_sample.tsv  per sample, method (each, and "any" = one row per read whichever methods kept it),
                              category set and band: leaked reads, human bases, reads with site data, bases compared,
                              donor-distinguishing sites (total, per read, distinct, reads with any), and with
                              --donor_variants_dir the graph-VCF variants carried (reads, distinct, per frequency bin)
                              and the GRCh38 donor sites not in the VCF
  identifying_pooled.tsv      the same summed over samples per group (all, and --sample_groups / --first_group_size),
                              with the per-sample median and range of distinct sites and the samples with none
  identifying_reads.tsv.gz    per read: its counts

  analysis/identifying_content.py --outdir out_hprc --donor_variants_dir donor_variants --first_group_size 10 \\
      --results results/identifying_content
"""
import argparse
import os

import numpy as np
import pandas as pd

import five_categories as fc
import paper_common as pc

# Columns of the pipeline's <sample>_donor_sites (paper-scores-pipeline, 2026-12-11); {c} is t2t or grch38
SITE_COLUMNS = {"read_id": "read_id", "kept_by": "kept_by", "donor_hap": "donor_hap",
                "n_compared": "n_compared_{c}", "n_ref_diff": "n_ref_diff_{c}", "n_donor_sites": "n_donor_sites_{c}",
                "donor_sites": "donor_sites_{c}"}
SITE_FILE = "{sample}_donor_sites"
VCF_COLUMNS = ["chrom", "pos", "ref", "alt", "gt", "af"]     # --donor_variants_dir/<sample>.tsv[.gz], no header
AF_EDGES = [0.01, 0.05]          # rare < 0.01 <= low_frequency < 0.05 <= common
BINS = ["rare", "low_frequency", "common", "unknown_af"]
CATEGORY_SETS = {"possible_human": fc.LEAK_CATEGORIES, "confirmed_human": ["strong_human"]}


def find_table(directory, sample, pattern):
    base = os.path.join(directory, sample, pattern.format(sample=sample))
    for ext, sep in ((".parquet", None), (".csv.gz", ","), (".csv", ","), (".tsv.gz", "\t"), (".tsv", "\t")):
        if os.path.exists(base + ext):
            df = pd.read_parquet(base + ext) if sep is None else pd.read_csv(base + ext, sep=sep, low_memory=False)
            df["read_id"] = pc.strip_ids(df["read_id"])
            return df
    return None


def contig(name):
    """chr1 from GRCh38#0#chr1 or GRCh38.chr1."""
    name = str(name).rsplit("#", 1)[-1]
    return name[len("GRCh38."):] if name.startswith("GRCh38.") else name


def parse_sites(value):
    """The site keys of a donor_sites_* value, "chr:pos:ref>alt;...", with the contig normalised."""
    if value is None or value != value:
        return []
    out = []
    for site in str(value).split(";"):
        parts = site.strip().rsplit(":", 2)
        if len(parts) != 3:
            continue
        out.append(f"{contig(parts[0])}:{parts[1]}:{parts[2].upper()}")
    return out


def site_summary(sites, coords="t2t"):
    """Per read (index read_id): n_compared, n_ref_diff, donor_sites and donor_site_keys (a set) in the chosen
    coordinates."""
    cols = ["n_compared", "n_ref_diff", "donor_sites", "donor_site_keys"]
    if sites is None or sites.empty:
        return pd.DataFrame(columns=cols)
    c = {k: v.format(c=coords) for k, v in SITE_COLUMNS.items()}
    s = sites.drop_duplicates("read_id").set_index("read_id")
    out = pd.DataFrame(index=s.index)
    for name, col in (("n_compared", c["n_compared"]), ("n_ref_diff", c["n_ref_diff"]),
                      ("donor_sites", c["n_donor_sites"])):
        out[name] = pd.to_numeric(s[col], errors="coerce") if col in s.columns else np.nan
    keys = s[c["donor_sites"]] if c["donor_sites"] in s.columns else pd.Series(np.nan, index=s.index)
    out["donor_site_keys"] = [set(parse_sites(v)) for v in keys]
    return out


def load_donor_variants(directory, sample):
    """{chrom:pos:ref>alt: af} of the donor's biallelic SNVs carrying the alternative allele, or None."""
    for ext in (".tsv.gz", ".tsv"):
        path = os.path.join(directory, sample + ext)
        if os.path.exists(path):
            t = pd.read_csv(path, sep="\t", header=None, dtype=str)   # no comment="#": contigs may hold "#"
            t = t[~t.iloc[:, 0].str.startswith("#")]
            t = t.iloc[:, :len(VCF_COLUMNS)]
            t.columns = VCF_COLUMNS[:t.shape[1]]
            if "af" not in t.columns:
                t["af"] = np.nan
            ref, alt = t["ref"].str.upper(), t["alt"].str.upper()
            keep = ref.str.match(r"^[ACGT]$") & alt.str.match(r"^[ACGT]$") & \
                t["gt"].astype(str).str.contains("1", regex=False)
            t, ref, alt = t[keep], ref[keep], alt[keep]
            key = t["chrom"].map(contig) + ":" + t["pos"].astype(str) + ":" + ref + ">" + alt
            return dict(zip(key, pd.to_numeric(t["af"], errors="coerce")))
    return None


def af_bin(af, edges=AF_EDGES):
    if af != af:
        return "unknown_af"
    if af < edges[0]:
        return "rare"
    if af < edges[1]:
        return "low_frequency"
    return "common"


def vcf_summary(sites, variants, edges=AF_EDGES):
    """Per read: n_vcf_variants_carried, n_grch38_sites_not_in_vcf and variant_keys [(key, af bin)], matching the
    read's GRCh38 donor sites to the donor's graph-VCF SNVs."""
    cols = ["n_vcf_variants_carried", "n_grch38_sites_not_in_vcf", "variant_keys"]
    if sites is None or sites.empty or variants is None:
        return pd.DataFrame(columns=cols)
    grch38 = site_summary(sites, "grch38")
    rows = []
    for keys in grch38["donor_site_keys"]:
        hit = [(k, af_bin(variants[k], edges)) for k in sorted(keys) if k in variants]
        rows.append((len(hit), len(keys) - len(hit), hit))
    return pd.DataFrame(rows, columns=cols, index=grch38.index)


def leaked(sample, tables, quality_edges, length_edges):
    frames = []
    for method, df in tables.items():
        if df is None:
            continue
        d = df[df["passes_filter"] & df["category"].isin(fc.LEAK_CATEGORIES)]
        if d.empty:
            continue
        frames.append(pd.DataFrame({"sample": sample, "method": method, "read_id": d[fc.COLUMNS["read_id"]].values,
                                    "category": d["category"].values,
                                    "read_length": fc.num(d, "read_length").values,
                                    "read_mean_q": fc.num(d, "read_mean_q").values}))
    if not frames:
        return pd.DataFrame()
    return pc.add_bands(pd.concat(frames, ignore_index=True), quality_edges, length_edges)


def attach(reads, sites, variants=None, coords="t2t", af_edges=AF_EDGES):
    """The leaked reads with their site counts (NaN where the sample has no site table) and VCF matches."""
    out = reads.copy()
    s = site_summary(sites, coords).reindex(out["read_id"])
    out["has_site_data"] = s["n_compared"].notna().values if sites is not None else False
    for c in ("n_compared", "n_ref_diff", "donor_sites"):
        out[c] = s[c].values if sites is not None else np.nan
    out["donor_site_keys"] = [k if isinstance(k, set) else set() for k in s["donor_site_keys"]]
    has_vcf = sites is not None and variants is not None
    v = vcf_summary(sites, variants, af_edges).reindex(out["read_id"])
    out["has_vcf_data"] = has_vcf
    out["n_vcf_variants_carried"] = v["n_vcf_variants_carried"].values if has_vcf else np.nan
    out["n_grch38_sites_not_in_vcf"] = v["n_grch38_sites_not_in_vcf"].values if has_vcf else np.nan
    out["variant_keys"] = [k if isinstance(k, list) else [] for k in v["variant_keys"]]
    return out


def summarise(g):
    has_sites = bool(g["has_site_data"].any()) if len(g) else False
    has_vcf = bool(g["has_vcf_data"].any()) if len(g) else False
    keys = set().union(*g["donor_site_keys"]) if len(g) else set()
    var = {}
    for lst in g["variant_keys"]:
        for k, b in lst:
            var[k] = b
    d = g[g["has_site_data"].astype(bool)]
    nums = lambda c: pd.to_numeric(d[c], errors="coerce")  # noqa: E731
    row = {"n_reads": len(g), "human_bases": float(g["read_length"].sum()),
           "n_reads_with_site_data": len(d) if has_sites else np.nan,
           "bases_compared": float(nums("n_compared").sum()) if has_sites else np.nan,
           "ref_diff_sites": float(nums("n_ref_diff").sum()) if has_sites else np.nan,
           "donor_sites": float(nums("donor_sites").sum()) if has_sites else np.nan,
           "donor_sites_per_read_mean": float(nums("donor_sites").mean()) if len(d) else np.nan,
           "donor_sites_per_read_median": float(nums("donor_sites").median()) if len(d) else np.nan,
           "n_reads_with_donor_sites": int((nums("donor_sites") > 0).sum()) if has_sites else np.nan,
           "distinct_donor_sites": len(keys) if has_sites else np.nan,
           "n_reads_carrying_vcf_variant": int((pd.to_numeric(g["n_vcf_variants_carried"]) > 0).sum())
           if has_vcf else np.nan,
           "grch38_sites_not_in_vcf": float(pd.to_numeric(g["n_grch38_sites_not_in_vcf"]).sum())
           if has_vcf else np.nan,
           "distinct_variants_carried": len(var) if has_vcf else np.nan}
    for b in BINS:
        row[f"distinct_variants_{b}"] = sum(1 for x in var.values() if x == b) if has_vcf else np.nan
    return row


def per_sample_rows(reads):
    rows = []
    if reads.empty:
        return rows
    for sample, s in reads.groupby("sample", sort=False):
        methods = [(m, h) for m, h in s.groupby("method", sort=False)] + [("any", s.drop_duplicates("read_id"))]
        for method, h in methods:
            for set_name, cats in CATEGORY_SETS.items():
                c = h[h["category"].isin(cats)]
                views = [("all", "all", c)] + [("quality", b, x) for b, x in c.groupby("quality_band")] + \
                        [("length", b, x) for b, x in c.groupby("length_band")]
                for band_type, band, x in views:
                    rows.append({"sample": sample, "method": method, "category_set": set_name,
                                 "band_type": band_type, "band": band, **summarise(x)})
    return rows


def pool(per_sample, groups):
    """Sums over samples per group. Distinct sites are summed too: each sample is its own donor."""
    if per_sample.empty:
        return per_sample
    sums = [c for c in per_sample.columns
            if c.startswith(("n_", "human_bases", "bases_", "ref_diff", "donor_sites", "grch38", "distinct_"))
            and "per_read" not in c]
    out = []
    for gname, g in pc.group_views(per_sample, groups):
        for key, h in g.groupby(["method", "category_set", "band_type", "band"], sort=False):
            row = {"group": gname, **dict(zip(["method", "category_set", "band_type", "band"], key)),
                   "n_samples": h["sample"].nunique()}
            for c in sums:
                row[c] = h[c].sum(min_count=1)
            d = h["distinct_donor_sites"]
            row["per_sample_median_distinct_sites"] = d.median()
            row["per_sample_min_distinct_sites"] = d.min()
            row["per_sample_max_distinct_sites"] = d.max()
            row["n_samples_no_donor_sites"] = int((d == 0).sum()) if d.notna().any() else np.nan
            out.append(row)
    return pd.DataFrame(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=pc.METHODS)
    ap.add_argument("--coords", choices=["t2t", "grch38"], default="t2t",
                    help="reference of the donor-site counts (default t2t, the pipeline's reference)")
    ap.add_argument("--donor_variants_dir",
                    help="the donors' graph-VCF SNVs, <sample>.tsv[.gz] with columns chrom pos ref alt gt af")
    ap.add_argument("--af_bins", nargs=2, type=float, default=AF_EDGES,
                    help="allele-frequency edges: rare < first <= low_frequency < second <= common")
    ap.add_argument("--quality_bands", nargs="+", type=float, default=pc.QUALITY_EDGES)
    ap.add_argument("--length_bands", nargs="+", type=float, default=pc.LENGTH_EDGES)
    ap.add_argument("--results", default="results/identifying_content")
    pc.add_group_args(ap)
    pc.add_category_args(ap)
    args = ap.parse_args(argv)
    results = pc.ensure_dir(args.results)
    params = pc.category_params(args)
    samples = args.samples or pc.discover_samples(args.outdir)
    groups = pc.load_groups(args, samples)
    frames = []
    for sample in samples:
        tables = {m: pc.categorised_kept(args.outdir, sample, m, params) for m in args.methods}
        r = leaked(sample, tables, args.quality_bands, args.length_bands)
        if r.empty:
            continue
        sites = find_table(args.outdir, sample, SITE_FILE)
        variants = load_donor_variants(args.donor_variants_dir, sample) if args.donor_variants_dir else None
        if sites is None:
            print(f"{sample}: no donor sites table; only reads and bases are counted")
        elif args.donor_variants_dir and variants is None:
            print(f"{sample}: no donor variant table in {args.donor_variants_dir}")
        frames.append(attach(r, sites, variants, args.coords, sorted(args.af_bins)))
    reads = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    per_sample = pd.DataFrame(per_sample_rows(reads))
    per_sample.to_csv(os.path.join(results, "identifying_per_sample.tsv"), sep="\t", index=False)
    pool(per_sample, groups).to_csv(os.path.join(results, "identifying_pooled.tsv"), sep="\t", index=False)
    if len(reads):
        out = reads.drop(columns=["donor_site_keys", "variant_keys"])
        out["n_distinct_variants_carried"] = [len(v) for v in reads["variant_keys"]]
        out.to_csv(os.path.join(results, "identifying_reads.tsv.gz"), sep="\t", index=False)
    print(f"wrote {results}")


if __name__ == "__main__":
    main()
