#!/usr/bin/env python3
"""Identifying content of the human reads that remain (paper Fig. 4c-d; Methods 11).

For every read a method kept that passes the filter and is possible human (strong human, weak human, cannot exclude;
confirmed human = strong human alone), count what it carries of its donor's genome. Two sources, two jobs (paper
outline, Result 4, settled 2026-12-10):

A. Donor-distinguishing sites, from the donor's own HPRC assembly (the per-read measure). The pipeline writes
   <outdir>/<sample>/<sample>_donor_sites (paper-scores-pipeline; SITE_COLUMNS): one row per read kept by any method
   that is a BLAST candidate, aligned to T2T-CHM13 and to the donor's better haplotype; n_compared (bases aligned in
   both), n_ref_diff (read differs from the reference), n_donor_sites (differs from the reference and equals the
   donor) and the sites themselves, "chr:pos:ref>alt;...". Substitutions only, in T2T-CHM13 coordinates.
B. Donor variants of the HPRC release 2 Minigraph-Cactus v2.1 CHM13 graph VCF, with a population allele frequency, for
   the common/rare split (joined here, all in CHM13 coordinates). --donor_variants_dir holds one table per donor,
   <sample>.tsv or .tsv.gz, no header, columns chrom, pos, ref, alt, gt[, af]: the donor's SNVs carrying an
   alternative allele, one alternative allele per row. --af_table (chrom, pos, ref, alt, af; no header) gives the
   frequencies, from the source named by --af_source (default 1000 Genomes on CHM13v2.0, 2504 unrelated samples);
   it takes precedence over an af column of the donor tables. A donor variant without a frequency is "unknown_af".
   A read's donor sites are matched to the donor's variants by chrom:pos:ref>alt. Contig names are compared in one
   form, chr1..chr22, chrX, chrY, chrM: the T2T mapping reference's RefSeq accessions (NC_060925.1, ...), GenBank
   accessions (CP068277.2, ...), PanSN names (CHM13#0#chr1), "CHM13." prefixes and bare names (1, X, MT) all map to
   it. The bcftools commands that make both tables are in analysis/paper_scores.md; the "regions" subcommand writes
   the positions of the donors' variants, in a frequency VCF's own contig names, to fetch only those frequencies:

     analysis/identifying_content.py regions --donor_variants_dir donor_variants --contigs contigs.txt --out regions.tsv

It is an upper bound on information present, not a re-identification: no matching is attempted. Below the cutoff a
non-reference base may be a basecall error, so per-band counts at low quality are inflated; the headline is taken
above the cutoff.

Outputs, in --results (band_type all, quality and length; --quality_bands, --length_bands):
  identifying_per_sample.tsv  per sample, method (each, and "any" = one row per read whichever methods kept it),
                              category set and band: leaked reads, human bases, reads with site data, bases compared,
                              donor-distinguishing sites (total, per read, distinct, reads with any), and with
                              --donor_variants_dir the graph-VCF variants carried (reads, distinct, per frequency bin)
                              and the donor sites not in the VCF; af_source names the frequency source
  identifying_pooled.tsv      the same summed over samples per group (all, and --sample_groups / --first_group_size),
                              with the per-sample median and range of distinct sites and the samples with none
  identifying_reads.tsv.gz    per read: its counts

With --variant_sites (variant_sites_reads.tsv.gz of analysis/variant_sites.py) each row also carries the known
variant positions the reads' human alignments span, with their population allele frequencies: n_variant_sites_spanned
(over the reads), n_distinct_variant_sites_spanned and the distinct positions per frequency bin, and
expected_log10_lr. Those are opportunities, counted from population frequencies alone, and they replace estimating
sites as aligned bases divided by a constant. The file is read as it is given: if it is missing, this script fails
rather than filling the columns in some other way.

  analysis/identifying_content.py --outdir out_hprc --donor_variants_dir donor_variants --af_table af.tsv.gz \\
      --first_group_size 10 --results results/identifying_content
"""
import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd

import five_categories as fc
import paper_common as pc

# Columns of the pipeline's <sample>_donor_sites (paper-scores-pipeline, 2026-12-11; T2T only since 2026-12-11)
SITE_COLUMNS = {"read_id": "read_id", "kept_by": "kept_by", "donor_hap": "donor_hap",
                "n_compared": "n_compared_t2t", "n_ref_diff": "n_ref_diff_t2t", "n_donor_sites": "n_donor_sites_t2t",
                "donor_sites": "donor_sites_t2t"}
SITE_FILE = "{sample}_donor_sites"
VCF_COLUMNS = ["chrom", "pos", "ref", "alt", "gt", "af"]     # --donor_variants_dir/<sample>.tsv[.gz], no header
AF_COLUMNS = ["chrom", "pos", "ref", "alt", "af"]            # --af_table, no header
AF_SOURCE = "1000G_CHM13v2.0_unrelated_2504"
# T2T-CHM13v2.0 (GCA_009914755.4 / GCF_009914755.1) accessions, from NCBI's assembly report
CHM13_ACCESSIONS = {**{f"CP0682{77 - i:02d}.2": f"chr{i + 1}" for i in range(22)},
                    **{f"NC_0609{25 + i:02d}.1": f"chr{i + 1}" for i in range(22)},
                    "CP068255.2": "chrX", "NC_060947.1": "chrX", "CP086569.2": "chrY", "NC_060948.1": "chrY",
                    "CP068254.1": "chrM"}
BARE = {**{str(i): f"chr{i}" for i in range(1, 23)}, "X": "chrX", "Y": "chrY", "M": "chrM", "MT": "chrM"}
VARIANT_SITE_COLUMNS = ["sample", "method", "read_id", "variant_sites"]   # of variant_sites_reads.tsv.gz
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
    """chr1 from NC_060925.1, CP068277.2, CHM13#0#chr1, CHM13.chr1, chr1 or 1 (chrM from MT); other names unchanged."""
    name = str(name).rsplit("#", 1)[-1]
    for prefix in ("CHM13.", "chm13."):
        if name.startswith(prefix):
            name = name[len(prefix):]
    return CHM13_ACCESSIONS.get(name) or BARE.get(name) or ("chrM" if name == "chrMT" else name)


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


def site_summary(sites):
    """Per read (index read_id): n_compared, n_ref_diff, donor_sites and donor_site_keys (a set), T2T coordinates."""
    cols = ["n_compared", "n_ref_diff", "donor_sites", "donor_site_keys"]
    if sites is None or sites.empty:
        return pd.DataFrame(columns=cols)
    c = SITE_COLUMNS
    s = sites.drop_duplicates("read_id").set_index("read_id")
    out = pd.DataFrame(index=s.index)
    for name, col in (("n_compared", c["n_compared"]), ("n_ref_diff", c["n_ref_diff"]),
                      ("donor_sites", c["n_donor_sites"])):
        out[name] = pd.to_numeric(s[col], errors="coerce") if col in s.columns else np.nan
    keys = s[c["donor_sites"]] if c["donor_sites"] in s.columns else pd.Series(np.nan, index=s.index)
    out["donor_site_keys"] = [set(parse_sites(v)) for v in keys]
    return out


def variant_path(directory, sample):
    for ext in (".tsv.gz", ".tsv"):
        path = os.path.join(directory, sample + ext)
        if os.path.exists(path):
            return path
    return None


def read_rows(path, columns, chunksize=None):
    """A headerless TSV with these columns (extra columns dropped, missing ones NaN), "#" lines skipped."""
    # names and index_col=False: short rows get NaN, extra columns are dropped (with a ParserWarning, silenced);
    # no comment="#": contig names may hold "#"
    kw = {"sep": "\t", "header": None, "dtype": str, "names": list(columns), "index_col": False}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", pd.errors.ParserWarning)
        chunks = pd.read_csv(path, chunksize=chunksize, **kw) if chunksize else [pd.read_csv(path, **kw)]
        for t in chunks:
            yield t[~t["chrom"].astype(str).str.startswith("#")]


def snv_keys(t):
    """(keys chrom:pos:REF>ALT, mask of single-base ACGT ref and alt) of a table with chrom, pos, ref, alt."""
    ref, alt = t["ref"].astype(str).str.upper(), t["alt"].astype(str).str.upper()
    keep = ref.str.match(r"^[ACGT]$") & alt.str.match(r"^[ACGT]$")
    return t["chrom"].map(contig) + ":" + t["pos"].astype(str) + ":" + ref + ">" + alt, keep


def load_donor_variants(directory, sample):
    """{chrom:pos:ref>alt: af} of the donor's SNVs carrying the alternative allele, or None."""
    path = variant_path(directory, sample)
    if path is None:
        return None
    t = next(read_rows(path, VCF_COLUMNS))
    key, keep = snv_keys(t)
    keep &= t["gt"].astype(str).str.contains("1", regex=False)
    return dict(zip(key[keep], pd.to_numeric(t.loc[keep, "af"], errors="coerce")))


def load_af_table(path, keys=None, chunksize=2_000_000):
    """{chrom:pos:ref>alt: af} of a frequency table (chrom, pos, ref, alt, af), only the keys given if any."""
    out = {}
    for t in read_rows(path, AF_COLUMNS, chunksize):
        key, keep = snv_keys(t)
        if keys is not None:
            keep &= key.isin(keys)
        out.update(zip(key[keep], pd.to_numeric(t.loc[keep, "af"], errors="coerce")))
    return out


def add_af(variants, af):
    """The donor's variants with the frequency table's af where it has one (NaN where it has none)."""
    if variants is None or af is None:
        return variants
    return {k: af.get(k, np.nan) for k in variants}


def regions(directory, contigs, samples=None):
    """chrom, pos of every donor's variants (sorted, unique), with the contig named as in `contigs` (a frequency
    VCF's own names, e.g. from bcftools index -s); variants on contigs not there are left out."""
    names = {contig(c): c for c in contigs}
    files = sorted(f for f in os.listdir(directory) if f.endswith((".tsv", ".tsv.gz")))
    rows = set()
    for f in files:
        sample = f[:-len(".tsv.gz")] if f.endswith(".gz") else f[:-len(".tsv")]
        if samples and sample not in samples:
            continue
        for key in load_donor_variants(directory, sample) or {}:
            chrom, pos, _ = key.rsplit(":", 2)
            if chrom in names:
                rows.add((names[chrom], int(pos)))
    return pd.DataFrame(sorted(rows), columns=["chrom", "pos"])


def af_bin(af, edges=AF_EDGES):
    if af != af:
        return "unknown_af"
    if af < edges[0]:
        return "rare"
    if af < edges[1]:
        return "low_frequency"
    return "common"


def vcf_summary(sites, variants, edges=AF_EDGES):
    """Per read: n_vcf_variants_carried, n_sites_not_in_vcf and variant_keys [(key, af bin)], matching the read's
    T2T donor sites to the donor's CHM13 graph-VCF SNVs."""
    cols = ["n_vcf_variants_carried", "n_sites_not_in_vcf", "variant_keys"]
    if sites is None or sites.empty or variants is None:
        return pd.DataFrame(columns=cols)
    t2t = site_summary(sites)
    rows = []
    for keys in t2t["donor_site_keys"]:
        hit = [(k, af_bin(variants[k], edges)) for k in sorted(keys) if k in variants]
        rows.append((len(hit), len(keys) - len(hit), hit))
    return pd.DataFrame(rows, columns=cols, index=t2t.index)


def load_variant_sites(path):
    """The per-read variant positions of analysis/variant_sites.py, indexed by (sample, method, read id):
    [(chrom:pos, frequency bin)] per read. A read of that table with no human alignment span has none."""
    if path is None:
        return None
    if not os.path.exists(path):
        raise SystemExit(f"--variant_sites {path} does not exist")
    t = pd.read_csv(path, sep="\t", dtype={"sample": str, "method": str, "read_id": str}, low_memory=False)
    missing = [c for c in VARIANT_SITE_COLUMNS if c not in t.columns]
    if missing:
        raise SystemExit(f"--variant_sites {path} has no column {', '.join(missing)}: it should be "
                         f"variant_sites_reads.tsv.gz of analysis/variant_sites.py")
    out = {}
    for sample, method, read_id, value in zip(t["sample"], t["method"], pc.strip_ids(t["read_id"]),
                                              t["variant_sites"]):
        sites = []
        if isinstance(value, str) and value:
            for site in value.split(";"):
                key, _, b = site.rpartition(":")
                if key:
                    sites.append((key, b))
        out[(sample, method, read_id)] = sites
    return out


def attach_variant_sites(reads, variant_sites):
    """The leaked reads with their spanned variant positions (an empty list where the table has no row)."""
    out = reads.copy()
    if variant_sites is None:
        out["has_variant_site_data"] = False
        out["spanned_site_keys"] = [[] for _ in range(len(out))]
        return out
    keys = list(zip(out["sample"], out["method"], out["read_id"]))
    out["has_variant_site_data"] = [k in variant_sites for k in keys]
    out["spanned_site_keys"] = [variant_sites.get(k, []) for k in keys]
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


def attach(reads, sites, variants=None, af_edges=AF_EDGES):
    """The leaked reads with their site counts (NaN where the sample has no site table) and VCF matches."""
    out = reads.copy()
    s = site_summary(sites).reindex(out["read_id"])
    out["has_site_data"] = s["n_compared"].notna().values if sites is not None else False
    for c in ("n_compared", "n_ref_diff", "donor_sites"):
        out[c] = s[c].values if sites is not None else np.nan
    out["donor_site_keys"] = [k if isinstance(k, set) else set() for k in s["donor_site_keys"]]
    has_vcf = sites is not None and variants is not None
    v = vcf_summary(sites, variants, af_edges).reindex(out["read_id"])
    out["has_vcf_data"] = has_vcf
    out["n_vcf_variants_carried"] = v["n_vcf_variants_carried"].values if has_vcf else np.nan
    out["n_sites_not_in_vcf"] = v["n_sites_not_in_vcf"].values if has_vcf else np.nan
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
           "sites_not_in_vcf": float(pd.to_numeric(g["n_sites_not_in_vcf"]).sum())
           if has_vcf else np.nan,
           "distinct_variants_carried": len(var) if has_vcf else np.nan}
    for b in BINS:
        row[f"distinct_variants_{b}"] = sum(1 for x in var.values() if x == b) if has_vcf else np.nan
    # known variant positions spanned (--variant_sites): opportunities, from population frequencies alone
    has_spanned = bool(g["has_variant_site_data"].any()) if "has_variant_site_data" in g.columns and len(g) else False
    spanned = {}
    n_spanned = 0
    for lst in (g["spanned_site_keys"] if "spanned_site_keys" in g.columns else []):
        n_spanned += len(lst)
        for k, b in lst:
            spanned[k] = b
    row["n_variant_sites_spanned"] = float(n_spanned) if has_spanned else np.nan
    row["n_distinct_variant_sites_spanned"] = len(spanned) if has_spanned else np.nan
    for b in BINS:
        row[f"distinct_variant_sites_spanned_{b}"] = sum(1 for x in spanned.values() if x == b) \
            if has_spanned else np.nan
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
            if c.startswith(("n_", "human_bases", "bases_", "ref_diff", "donor_sites", "sites_", "distinct_"))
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


def regions_main(argv):
    ap = argparse.ArgumentParser(prog="identifying_content.py regions",
                                 description="positions of the donors' variants, for bcftools view -R on a frequency VCF")
    ap.add_argument("--donor_variants_dir", required=True)
    ap.add_argument("--contigs", required=True, help="the frequency VCF's contig names, one per line (first column)")
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    contigs = pd.read_csv(args.contigs, sep="\t", header=None, dtype=str, usecols=[0])[0].tolist()
    r = regions(args.donor_variants_dir, contigs, args.samples)
    r.to_csv(args.out, sep="\t", header=False, index=False)
    print(f"wrote {len(r)} positions to {args.out}")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "regions":
        return regions_main(argv[1:])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=pc.METHODS)
    ap.add_argument("--donor_variants_dir",
                    help="the donors' CHM13 graph-VCF SNVs, <sample>.tsv[.gz] with columns chrom pos ref alt gt [af]")
    ap.add_argument("--variant_sites",
                    help="variant_sites_reads.tsv.gz of analysis/variant_sites.py: the known variant positions each "
                         "released read's human alignment spans, with their frequency bins")
    ap.add_argument("--af_table", help="allele frequencies in CHM13 coordinates, chrom pos ref alt af (no header); "
                                       "takes precedence over the donor tables' af")
    ap.add_argument("--af_source", default=AF_SOURCE,
                    help=f"name of the frequency source, of --af_table or of the donor tables' af column (the "
                         f"pipeline's --af_source; default {AF_SOURCE}, the pipeline's 1000g)")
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
    variant_sites = load_variant_sites(args.variant_sites)
    af = None
    if args.af_table and args.donor_variants_dir:
        wanted = set()
        for sample in samples:
            wanted.update(load_donor_variants(args.donor_variants_dir, sample) or {})
        af = load_af_table(args.af_table, wanted)
        print(f"{len(af)} of {len(wanted)} donor variants have a frequency in {args.af_table}")
    frames = []
    for sample in samples:
        tables = {m: pc.categorised_kept(args.outdir, sample, m, params) for m in args.methods}
        r = leaked(sample, tables, args.quality_bands, args.length_bands)
        if r.empty:
            continue
        sites = find_table(args.outdir, sample, SITE_FILE)
        variants = add_af(load_donor_variants(args.donor_variants_dir, sample), af) if args.donor_variants_dir else None
        if sites is None:
            print(f"{sample}: no donor sites table; only reads and bases are counted")
        elif args.donor_variants_dir and variants is None:
            print(f"{sample}: no donor variant table in {args.donor_variants_dir}")
        frames.append(attach_variant_sites(attach(r, sites, variants, sorted(args.af_bins)), variant_sites))
    reads = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    per_sample = pd.DataFrame(per_sample_rows(reads))
    pooled = pool(per_sample, groups)
    for table in (per_sample, pooled):
        if len(table):
            table["af_source"] = args.af_source if args.donor_variants_dir \
                else ""
    per_sample.to_csv(os.path.join(results, "identifying_per_sample.tsv"), sep="\t", index=False)
    pooled.to_csv(os.path.join(results, "identifying_pooled.tsv"), sep="\t", index=False)
    if len(reads):
        out = reads.drop(columns=["donor_site_keys", "variant_keys", "spanned_site_keys"], errors="ignore")
        out["n_distinct_variants_carried"] = [len(v) for v in reads["variant_keys"]]
        if "spanned_site_keys" in reads.columns:
            out["n_variant_sites_spanned"] = [len(v) for v in reads["spanned_site_keys"]]
        out.to_csv(os.path.join(results, "identifying_reads.tsv.gz"), sep="\t", index=False)
    print(f"wrote {results}")


if __name__ == "__main__":
    main()
