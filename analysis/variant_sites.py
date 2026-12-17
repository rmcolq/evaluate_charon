#!/usr/bin/env python3
"""Known variant positions the released reads span, with their population allele frequencies (paper Fig. 4b-c).

Replaces the order-of-magnitude estimate "aligned bases / 1,200" with a count: for every read a method kept that is
possible human (strong human, weak human, cannot exclude; confirmed human = strong human alone), intersect its human
alignment's reference span with the variant positions of a population frequency table, and count the distinct
positions, split by allele frequency. The count is correct for the donor's ancestry and for the region by
construction, which a single constant is not, and it carries the per-site frequencies the likelihood-ratio panel
needs. It uses population frequencies only: no donor genotypes, nothing identifying.

A read's span is its best human alignment's reference interval, `human_aln_ref` and `human_aln_pos` to
`human_aln_end` of the pipeline's per-read tables (as `annot_class` uses). A read with no human alignment (unmapped,
or only a non-human one) spans nothing and is counted apart, not as zero. A read whose alignment is split spans only
its best piece here: the pipeline records no other, so long split reads are a slight undercount. The residue's reads
are short and almost always in one piece.

A spanned position is an opportunity, not a genotype: at 1x a read shows one allele and cannot show that the
position is heterozygous at all. `expected_log10_lr` is in the same spirit: summing p(2 - p) x log10(1/p) over the
distinct positions gives the evidence a residue of this composition would be expected to carry about a *random*
donor, from frequencies alone. It is an upper bound on information present, not a re-identification.

Frequencies (--af_table): chrom, pos, ref, alt, af, no header, in CHM13 coordinates, the format
analysis/identifying_content.py already reads. The pipeline downloads the 1000 Genomes CHM13v2.0 VCFs
(`modules/hprc_donors.nf`, `kg_url()`); to turn the part of them this needs into a table, write the spans first and
read only those regions:

  analysis/variant_sites.py regions --outdir out_hprc --contigs contigs.txt --out spans.tsv
  for f in af/*.vcf.gz; do
      tabix -l "$f" > file_contigs.txt
      { tabix -h -R spans.tsv "$f" | bcftools view -v snps -Ou | bcftools norm -m -any -Ou \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/AF\\n' > part.tsv ; } 2> query.err || rc=$?
      bin/check_vcf_query.sh --file "$f" --regions spans.tsv --contigs file_contigs.txt --result part.tsv \\
        --stderr query.err --status "${rc:-0}" --counts af_query_counts.tsv || exit 1
      cat part.tsv
  done | gzip > af_spans.tsv.gz

(bin/check_vcf_query.sh fails the loop if a file's read comes back short: bcftools/tabix can die partway through a
file, print a read error and still exit 0, and the missing positions would look like positions with no frequency.)

(`contigs.txt`: the frequency VCFs' own contig names, one per line, e.g. from `tabix -l`. The 1000 Genomes files
carry per-superpopulation counts rather than an AF tag; `modules/hprc_donors.nf` `donor_af` shows the summation.)

Outputs, in --results:
  variant_sites_per_sample.tsv  per sample, method (each, and "any" = one row per read whichever methods kept it) and
                                category set: reads, reads with and without a human span, bases spanned, variant
                                positions spanned (total over reads and distinct), distinct positions per frequency
                                bin (rare / low_frequency / common / unknown_af), positions per kb, reads spanning
                                any, and expected_log10_lr over the distinct positions
  variant_sites_pooled.tsv      the same summed per group (all, and --sample_groups / --first_group_size)
  variant_sites_reads.tsv.gz    per read: its span, its positions and their bins, for a later per-read score

  analysis/variant_sites.py --outdir out_hprc --af_table af_spans.tsv.gz --first_group_size 10 \\
      --results results/variant_sites
"""
import argparse
import math
import os
import sys

import numpy as np
import pandas as pd

import five_categories as fc
import identifying_content as ic
import paper_common as pc

SPAN_COLUMNS = ("human_aln_ref", "human_aln_pos", "human_aln_end")
BIN_ORDER = ic.BINS                      # rare, low_frequency, common, unknown_af
CATEGORY_SETS = ic.CATEGORY_SETS


def spans(df):
    """(contig, start, end) of each read's best human alignment, 1-based inclusive; NaN start where it has none."""
    ref = df[SPAN_COLUMNS[0]] if SPAN_COLUMNS[0] in df.columns else pd.Series("", index=df.index)
    start = pd.to_numeric(df[SPAN_COLUMNS[1]], errors="coerce") if SPAN_COLUMNS[1] in df.columns \
        else pd.Series(np.nan, index=df.index)
    end = pd.to_numeric(df[SPAN_COLUMNS[2]], errors="coerce") if SPAN_COLUMNS[2] in df.columns \
        else pd.Series(np.nan, index=df.index)
    contigs = [ic.contig(c) if isinstance(c, str) and c else "" for c in ref]
    ok = start.notna() & end.notna() & (end >= start) & pd.Series([bool(c) for c in contigs], index=df.index)
    return pd.DataFrame({"contig": contigs, "start": start.where(ok), "end": end.where(ok)}, index=df.index)


def released(outdir, sample, methods, params):
    """The reads each method kept, in the possible-human categories, with their spans. One frame, or empty."""
    frames = []
    for method in methods:
        df = pc.categorised_kept(outdir, sample, method, params)
        if df is None:
            continue
        d = df[df["passes_filter"] & df["category"].isin(fc.LEAK_CATEGORIES)]
        if d.empty:
            continue
        s = spans(d)
        frames.append(pd.DataFrame({"sample": sample, "method": method,
                                    "read_id": d[fc.COLUMNS["read_id"]].astype(str).values,
                                    "category": d["category"].values,
                                    "read_length": fc.num(d, "read_length").values,
                                    "contig": s["contig"].values, "span_start": s["start"].values,
                                    "span_end": s["end"].values}))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


class Frequencies:
    """The variant positions of a frequency table, by contig: sorted positions and the allele frequency of each
    (the highest over the alternative alleles there; NaN where the table gives none)."""

    def __init__(self, by_contig):
        self.positions = {c: np.array(sorted(d), dtype=np.int64) for c, d in by_contig.items()}
        self.af = {c: np.array([by_contig[c][p] for p in sorted(by_contig[c])], dtype=float)
                   for c in by_contig}

    @property
    def n_positions(self):
        return sum(len(p) for p in self.positions.values())

    def spanned(self, contig, start, end):
        """[(pos, af)] of the positions in [start, end] of this contig."""
        positions = self.positions.get(contig)
        if positions is None or len(positions) == 0:
            return []
        lo = int(np.searchsorted(positions, start, side="left"))
        hi = int(np.searchsorted(positions, end, side="right"))
        return [(int(positions[i]), float(self.af[contig][i])) for i in range(lo, hi)]


def load_frequencies(path, chunksize=2_000_000):
    """Frequencies of a headerless chrom, pos, ref, alt, af table (SNVs; the contig names normalised)."""
    by_contig = {}
    for t in ic.read_rows(path, ic.AF_COLUMNS, chunksize):
        if t.empty:
            continue
        key, keep = ic.snv_keys(t)
        t = t[keep]
        if t.empty:
            continue
        contigs = t["chrom"].map(ic.contig)
        positions = pd.to_numeric(t["pos"], errors="coerce")
        af = pd.to_numeric(t["af"], errors="coerce")
        for c, p, a in zip(contigs, positions, af):
            if p != p:
                continue
            d = by_contig.setdefault(c, {})
            p = int(p)
            old = d.get(p)
            # one position, several alternative alleles: the highest frequency, and a frequency beats none
            if old is None or (a == a and not (old == old and old >= a)):
                d[p] = a
    return Frequencies(by_contig)


def expected_log10_lr(afs):
    """Sum of p(2 - p) log10(1/p) over the frequencies given: the evidence a residue spanning these positions would
    be expected to carry about a random donor. Positions without a frequency, and p outside (0, 1), add nothing."""
    total = 0.0
    for p in afs:
        if p != p or p <= 0 or p >= 1:
            continue
        total += p * (2 - p) * math.log10(1 / p)
    return total


def site_key(contig, pos):
    return f"{contig}:{pos}"


def count_reads(reads, frequencies, edges=ic.AF_EDGES):
    """The released reads with the variant positions their span covers: has_span, span_bases, n_variant_sites, the
    count per frequency bin, expected_log10_lr and site_keys [(key, bin)]."""
    out = reads.copy()
    if out.empty:
        return out
    has_span = out["span_start"].notna() & out["span_end"].notna()
    out["has_span"] = has_span.values
    out["span_bases"] = (out["span_end"] - out["span_start"] + 1).where(has_span)
    keys, counts, bins_per_read, lrs = [], [], [], []
    for row in out.itertuples(index=False):
        if not row.has_span:
            keys.append([])
            counts.append(np.nan)
            bins_per_read.append({b: np.nan for b in BIN_ORDER})
            lrs.append(np.nan)
            continue
        found = frequencies.spanned(row.contig, int(row.span_start), int(row.span_end))
        hit = [(site_key(row.contig, pos), ic.af_bin(af, edges)) for pos, af in found]
        keys.append(hit)
        counts.append(len(hit))
        per_bin = {b: 0 for b in BIN_ORDER}
        for _, b in hit:
            per_bin[b] += 1
        bins_per_read.append(per_bin)
        lrs.append(expected_log10_lr([af for _, af in found]))
    out["n_variant_sites"] = counts
    for b in BIN_ORDER:
        out[f"n_variant_sites_{b}"] = [d[b] for d in bins_per_read]
    out["expected_log10_lr"] = lrs
    out["site_keys"] = keys
    return out


def summarise(g):
    """One row for a set of reads: spans, distinct positions and their bins, and the expected log10 LR."""
    n_with_span = int(g["has_span"].sum()) if len(g) else 0
    sites = {}
    for lst in g["site_keys"]:
        for key, b in lst:
            sites[key] = b
    counts = pd.to_numeric(g["n_variant_sites"], errors="coerce") if len(g) else pd.Series(dtype=float)
    span_bases = pd.to_numeric(g["span_bases"], errors="coerce").sum() if len(g) else 0.0
    row = {"n_reads": len(g), "n_reads_with_span": n_with_span, "n_reads_without_span": len(g) - n_with_span,
           "human_bases": float(pd.to_numeric(g["read_length"], errors="coerce").sum()) if len(g) else 0.0,
           "span_bases": float(span_bases),
           "n_variant_sites": float(counts.sum()) if n_with_span else np.nan,
           "n_distinct_variant_sites": len(sites) if n_with_span else np.nan,
           "n_reads_with_variant_site": int((counts > 0).sum()) if n_with_span else np.nan,
           "variant_sites_per_read_mean": float(counts.mean()) if n_with_span else np.nan,
           "variant_sites_per_read_median": float(counts.median()) if n_with_span else np.nan,
           "variant_sites_per_kb": (float(counts.sum()) / span_bases * 1000) if span_bases else np.nan,
           "expected_log10_lr": float(pd.to_numeric(g["expected_log10_lr"], errors="coerce").sum())
           if n_with_span else np.nan}
    for b in BIN_ORDER:
        row[f"n_distinct_variant_sites_{b}"] = sum(1 for x in sites.values() if x == b) if n_with_span else np.nan
    return row


def per_sample_rows(reads):
    rows = []
    if reads.empty:
        return rows
    for sample, s in reads.groupby("sample", sort=False):
        methods = [(m, h) for m, h in s.groupby("method", sort=False)] + [("any", s.drop_duplicates("read_id"))]
        for method, h in methods:
            for set_name, cats in CATEGORY_SETS.items():
                rows.append({"sample": sample, "method": method, "category_set": set_name,
                             **summarise(h[h["category"].isin(cats)])})
    return rows


def pool(per_sample, groups):
    """Sums over the samples of a group. Distinct positions are summed: each sample is its own donor and its own
    residue, so the same position in two samples is two opportunities."""
    if per_sample.empty:
        return per_sample
    sums = [c for c in per_sample.columns
            if c.startswith(("n_", "human_bases", "span_bases", "expected_")) and "per_read" not in c]
    out = []
    for gname, g in pc.group_views(per_sample, groups):
        for key, h in g.groupby(["method", "category_set"], sort=False):
            row = {"group": gname, **dict(zip(["method", "category_set"], key)),
                   "n_samples": h["sample"].nunique()}
            for c in sums:
                row[c] = h[c].sum(min_count=1)
            d = h["n_distinct_variant_sites"]
            row["per_sample_median_distinct_sites"] = d.median()
            row["per_sample_min_distinct_sites"] = d.min()
            row["per_sample_max_distinct_sites"] = d.max()
            row["n_samples_no_variant_site"] = int((d == 0).sum()) if d.notna().any() else np.nan
            row["variant_sites_per_kb"] = row["n_variant_sites"] / row["span_bases"] * 1000 \
                if row.get("span_bases") else np.nan
            out.append(row)
    return pd.DataFrame(out)


def regions_main(argv):
    ap = argparse.ArgumentParser(prog="variant_sites.py regions",
                                 description="the released reads' human alignment spans, for tabix -R / bcftools -R "
                                             "on a frequency VCF")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=pc.METHODS)
    ap.add_argument("--contigs", help="the frequency VCF's contig names, one per line (first column); without it the "
                                      "spans are written as chr1, chrX, ... Spans on other contigs are left out")
    ap.add_argument("--pad", type=int, default=0, help="bases to add each side of every span (default 0)")
    ap.add_argument("--out", required=True)
    pc.add_category_args(ap)
    args = ap.parse_args(argv)
    params = pc.category_params(args)
    samples = args.samples or pc.discover_samples(args.outdir)
    intervals = set()
    for sample in samples:
        reads = released(args.outdir, sample, args.methods, params)
        if reads.empty:
            continue
        have = reads[reads["span_start"].notna()]
        for row in have.itertuples(index=False):
            intervals.add((row.contig, max(1, int(row.span_start) - args.pad), int(row.span_end) + args.pad))
    names = None
    if args.contigs:
        contigs = pd.read_csv(args.contigs, sep="\t", header=None, dtype=str, usecols=[0])[0].tolist()
        names = {ic.contig(c): c for c in contigs}
    rows = []
    for contig, start, end in sorted(intervals):
        if names is not None and contig not in names:
            continue
        rows.append((names[contig] if names is not None else contig, start, end))
    merged = []
    for contig, start, end in rows:
        if merged and merged[-1][0] == contig and start <= merged[-1][2] + 1:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([contig, start, end])
    pd.DataFrame(merged, columns=["chrom", "start", "end"]).to_csv(args.out, sep="\t", header=False, index=False)
    print(f"wrote {len(merged)} spans to {args.out}")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "regions":
        return regions_main(argv[1:])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=pc.METHODS)
    ap.add_argument("--af_table", required=True,
                    help="population allele frequencies in CHM13 coordinates, chrom pos ref alt af (no header), "
                         "covering at least the released reads' spans (see the \"regions\" subcommand)")
    ap.add_argument("--af_source", default=ic.AF_SOURCE, help=f"name of the frequency source (default {ic.AF_SOURCE})")
    ap.add_argument("--af_bins", nargs=2, type=float, default=ic.AF_EDGES,
                    help="allele-frequency edges: rare < first <= low_frequency < second <= common")
    ap.add_argument("--results", default="results/variant_sites")
    pc.add_group_args(ap)
    pc.add_category_args(ap)
    args = ap.parse_args(argv)
    # the frequencies are the whole point of this script: without them there is no count to fall back on
    if not os.path.exists(args.af_table):
        raise SystemExit(f"--af_table {args.af_table} does not exist: no allele frequencies, so no variant sites. "
                         f"Write the spans with the \"regions\" subcommand and read the frequency VCFs there.")
    frequencies = load_frequencies(args.af_table)
    if frequencies.n_positions == 0:
        raise SystemExit(f"--af_table {args.af_table} holds no SNV positions (chrom pos ref alt af, no header). "
                         f"Refusing to report zero spanned sites, which would look like a real count.")
    print(f"{frequencies.n_positions} variant positions in {args.af_table}")
    results = pc.ensure_dir(args.results)
    params = pc.category_params(args)
    samples = args.samples or pc.discover_samples(args.outdir)
    groups = pc.load_groups(args, samples)
    frames = []
    for sample in samples:
        reads = released(args.outdir, sample, args.methods, params)
        if reads.empty:
            continue
        frames.append(count_reads(reads, frequencies, sorted(args.af_bins)))
    reads = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    per_sample = pd.DataFrame(per_sample_rows(reads))
    pooled = pool(per_sample, groups)
    for table in (per_sample, pooled):
        if len(table):
            table["af_source"] = args.af_source
    per_sample.to_csv(os.path.join(results, "variant_sites_per_sample.tsv"), sep="\t", index=False)
    pooled.to_csv(os.path.join(results, "variant_sites_pooled.tsv"), sep="\t", index=False)
    if len(reads):
        out = reads.drop(columns=["site_keys"])
        out["variant_sites"] = [";".join(f"{k}:{b}" for k, b in lst) for lst in reads["site_keys"]]
        out.to_csv(os.path.join(results, "variant_sites_reads.tsv.gz"), sep="\t", index=False)
    print(f"wrote {results}")


if __name__ == "__main__":
    main()
