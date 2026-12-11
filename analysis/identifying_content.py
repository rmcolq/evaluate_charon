#!/usr/bin/env python3
"""Identifying content of the human reads that remain (paper Fig. 4c-d; Methods 11).

For every read a method kept that passes the filter and is possible human (strong human, weak human, cannot exclude;
confirmed human = strong human alone), count what it carries of its donor's genome. Two sources, two jobs (paper
outline, Result 4, settled 2026-12-10):

A. Donor-distinguishing sites, from the donor's own HPRC assembly (the per-read measure). Input per sample:
   <sample>_donor_sites (.parquet, .tsv.gz or .csv.gz; ASSUMED, see SITE_COLUMNS): one row per read and reference
   position where the read differs from the reference (T2T), with the donor's two haplotype bases at that position.
   A site is donor-distinguishing when the read base equals a donor haplotype base and differs from the reference
   (or the table's own donor_distinguishing column, if it has one).
B. Donor variants from the Minigraph-Cactus v2.1 GRCh38 graph VCF (coordinates, and the common/rare split). Input per
   sample: <sample>_donor_vcf_alleles (ASSUMED, see VCF_COLUMNS): one row per read and donor-genotyped variant it
   overlaps on GRCh38, with the read's allele, the donor genotype and a population allele frequency (gnomAD or
   1000G). Only biallelic SNVs are counted (graph decomposition mixes in complex alleles).

It is an upper bound on information present, not a re-identification: no matching is attempted. Below the cutoff a
non-reference base may be a basecall error, so per-band counts at low quality are inflated; the headline is taken
above the cutoff.

Outputs, in --results (band_type all, quality and length; --quality_bands, --length_bands):
  identifying_per_sample.tsv  per sample, method (each, and "any" = one row per read whichever methods kept it),
                              category set and band: leaked reads, human bases, reads with site data, donor-
                              distinguishing sites (total, per read, distinct), reads overlapping a donor variant,
                              reads carrying its alternative allele, distinct variants carried per frequency bin
  identifying_pooled.tsv      the same summed over samples per group (all, and --sample_groups /
                              --first_group_size), with the per-sample median and range of distinct sites and the
                              samples with none
  identifying_reads.tsv.gz    per read: its sites and alleles

  analysis/identifying_content.py --outdir out_hprc --sites_dir donor_sites --first_group_size 10 \\
      --results results/identifying_content
"""
import argparse
import os

import numpy as np
import pandas as pd

import five_categories as fc
import paper_common as pc

# ASSUMED column names of the per-read site tables (to be confirmed by paper-scores-pipeline, C1 item 6)
SITE_COLUMNS = {"read_id": "read_id", "contig": "ref_contig", "pos": "ref_pos", "ref_base": "ref_base",
                "read_base": "read_base", "hap1_base": "donor_hap1_base", "hap2_base": "donor_hap2_base",
                "donor_distinguishing": "donor_distinguishing"}
VCF_COLUMNS = {"read_id": "read_id", "chrom": "chrom", "pos": "pos", "ref": "ref", "alt": "alt",
               "read_allele": "read_allele", "donor_gt": "donor_gt", "af": "af"}
SITE_FILE = "{sample}_donor_sites"
VCF_FILE = "{sample}_donor_vcf_alleles"
AF_EDGES = [0.01, 0.05]          # rare < 0.01 <= low_frequency < 0.05 <= common
CATEGORY_SETS = {"possible_human": fc.LEAK_CATEGORIES, "confirmed_human": ["strong_human"]}


def find_table(directory, sample, pattern):
    base = os.path.join(directory, sample, pattern.format(sample=sample))
    for ext, kw in ((".parquet", None), (".tsv.gz", "\t"), (".tsv", "\t"), (".csv.gz", ","), (".csv", ",")):
        if os.path.exists(base + ext):
            if kw is None:
                df = pd.read_parquet(base + ext)
            else:
                df = pd.read_csv(base + ext, sep=kw, low_memory=False)
            df["read_id"] = pc.strip_ids(df["read_id"])
            return df
    return None


def site_summary(sites):
    """Per read: n_sites_compared, donor_sites (count) and the set of distinct donor sites (contig:pos:base)."""
    c = SITE_COLUMNS
    if sites is None or sites.empty:
        return pd.DataFrame(columns=["n_sites_compared", "donor_sites", "donor_site_keys"])
    read = sites[c["read_base"]].astype(str).str.upper()
    if c["donor_distinguishing"] in sites.columns:
        dd = sites[c["donor_distinguishing"]].map(lambda v: str(v).strip().lower() in ("true", "1", "1.0", "yes"))
    else:
        ref = sites[c["ref_base"]].astype(str).str.upper()
        h1 = sites[c["hap1_base"]].fillna("").astype(str).str.upper()
        h2 = sites[c["hap2_base"]].fillna("").astype(str).str.upper()
        dd = (read != ref) & ((read == h1) | (read == h2))
    key = sites[c["contig"]].astype(str) + ":" + sites[c["pos"]].astype(str) + ":" + read
    f = pd.DataFrame({"read_id": sites["read_id"].values, "dd": dd.values.astype(bool), "key": key.values})
    g = f.groupby("read_id")
    out = pd.DataFrame({"n_sites_compared": g.size(), "donor_sites": g["dd"].sum()})
    out["donor_site_keys"] = f[f["dd"]].groupby("read_id")["key"].agg(lambda s: set(s))
    out["donor_site_keys"] = out["donor_site_keys"].map(lambda v: v if isinstance(v, set) else set())
    return out


def af_bin(af, edges=AF_EDGES):
    if af != af:
        return "unknown_af"
    if af < edges[0]:
        return "rare"
    if af < edges[1]:
        return "low_frequency"
    return "common"


def vcf_summary(alleles, edges=AF_EDGES):
    """Per read: overlaps_donor_variant, carries_alt (counts) and {af_bin: set of variant keys carried}. Biallelic
    SNVs where the donor carries the alternative allele only."""
    c = VCF_COLUMNS
    cols = ["n_donor_variants_overlapped", "n_alt_alleles_carried", "variant_keys"]
    if alleles is None or alleles.empty:
        return pd.DataFrame(columns=cols)
    ref = alleles[c["ref"]].astype(str).str.upper()
    alt = alleles[c["alt"]].astype(str).str.upper()
    snv = (ref.str.len() == 1) & (alt.str.len() == 1) & ref.str.match(r"^[ACGT]$") & alt.str.match(r"^[ACGT]$")
    gt = alleles[c["donor_gt"]].astype(str)
    donor_alt = gt.str.contains("1", regex=False)
    a = alleles[c["read_allele"]].astype(str).str.upper()
    carries = (a == alt) | (a == "ALT") | (a == "1")
    af = pd.to_numeric(alleles[c["af"]], errors="coerce") if c["af"] in alleles.columns \
        else pd.Series(np.nan, index=alleles.index)
    key = alleles[c["chrom"]].astype(str) + ":" + alleles[c["pos"]].astype(str) + ":" + ref + ">" + alt
    f = pd.DataFrame({"read_id": alleles["read_id"].values, "ov": (snv & donor_alt).values,
                      "carry": (snv & donor_alt & carries).values, "key": key.values,
                      "bin": [af_bin(x, edges) for x in af]})
    g = f.groupby("read_id")
    out = pd.DataFrame({"n_donor_variants_overlapped": g["ov"].sum(), "n_alt_alleles_carried": g["carry"].sum()})
    carried = f[f["carry"]]
    out["variant_keys"] = carried.groupby("read_id").apply(
        lambda d: [(k, b) for k, b in zip(d["key"], d["bin"])], include_groups=False) if len(carried) else np.nan
    out["variant_keys"] = out["variant_keys"].map(lambda v: v if isinstance(v, list) else [])
    return out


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


def attach(reads, sites, alleles, af_edges=AF_EDGES):
    s, v = site_summary(sites), vcf_summary(alleles, af_edges)
    out = reads.copy()
    has_sites = sites is not None
    has_vcf = alleles is not None
    js, jv = s.reindex(out["read_id"]), v.reindex(out["read_id"])
    out["has_site_data"] = js["n_sites_compared"].notna().values if has_sites else False
    out["n_sites_compared"] = js["n_sites_compared"].fillna(0).values if has_sites else np.nan
    out["donor_sites"] = js["donor_sites"].fillna(0).values if has_sites else np.nan
    out["donor_site_keys"] = [k if isinstance(k, set) else set() for k in js["donor_site_keys"]]
    out["has_vcf_data"] = has_vcf
    out["n_donor_variants_overlapped"] = jv["n_donor_variants_overlapped"].fillna(0).values if has_vcf else np.nan
    out["n_alt_alleles_carried"] = jv["n_alt_alleles_carried"].fillna(0).values if has_vcf else np.nan
    out["variant_keys"] = [k if isinstance(k, list) else [] for k in jv["variant_keys"]]
    return out


BINS = ["rare", "low_frequency", "common", "unknown_af"]


def summarise(g):
    has_sites = bool(g["has_site_data"].any()) if len(g) else False
    has_vcf = bool(g["has_vcf_data"].any()) if len(g) else False
    keys = set().union(*g["donor_site_keys"]) if len(g) else set()
    var = {}
    for lst in g["variant_keys"]:
        for k, b in lst:
            var[k] = b
    row = {"n_reads": len(g), "human_bases": float(g["read_length"].sum()),
           "n_reads_with_site_data": int(g["has_site_data"].sum()) if has_sites else np.nan,
           "donor_sites": float(g["donor_sites"].sum()) if has_sites else np.nan,
           "donor_sites_per_read_mean": float(g["donor_sites"].mean()) if has_sites else np.nan,
           "donor_sites_per_read_median": float(g["donor_sites"].median()) if has_sites else np.nan,
           "n_reads_with_donor_sites": int((g["donor_sites"] > 0).sum()) if has_sites else np.nan,
           "distinct_donor_sites": len(keys) if has_sites else np.nan,
           "n_reads_overlapping_donor_variant": int((g["n_donor_variants_overlapped"] > 0).sum()) if has_vcf else np.nan,
           "n_reads_carrying_alt": int((g["n_alt_alleles_carried"] > 0).sum()) if has_vcf else np.nan,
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
    if per_sample.empty:
        return per_sample
    sums = [c for c in per_sample.columns if c.startswith(("n_", "human_bases", "donor_sites", "distinct_"))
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
    ap.add_argument("--sites_dir", help="folder with <sample>/<sample>_donor_sites and _donor_vcf_alleles "
                                        "(default --outdir)")
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=fc.METHODS)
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
    sites_dir = args.sites_dir or args.outdir
    frames = []
    for sample in samples:
        tables = {m: pc.categorised_kept(args.outdir, sample, m, params) for m in args.methods}
        r = leaked(sample, tables, args.quality_bands, args.length_bands)
        if r.empty:
            continue
        sites = find_table(sites_dir, sample, SITE_FILE)
        alleles = find_table(sites_dir, sample, VCF_FILE)
        if sites is None and alleles is None:
            print(f"{sample}: no donor site or VCF allele table; only reads and bases are counted")
        frames.append(attach(r, sites, alleles, sorted(args.af_bins)))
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
