#!/usr/bin/env python3
"""Where in the human genome do the leaked reads come from?

Reads the per-read leak tables the pipeline writes (`<outdir>/<sample>/<sample>_<classifier>_leaks.parquet` or
`.csv.gz`: every read a method kept, with its mapping, BLAST result and leak tier) and takes the reads at or above
`--min_tier` (default 2: maps to a human contig of the reference with enough of the read aligned at good MAPQ; 3 adds
a BLAST human hit, 4 human-specific). These are the pipeline's own leak definitions (docs/details.md), so short or
ambiguous hits of microbial reads to T2T are not counted. Writes, per sample and classifier:

  * leak_reads.tsv   one row per leaked read: locus (primary alignment), MAPQ, divergence, aligned and read length
  * leak_loci.tsv    reads merged into loci (alignments within --merge_dist bp), with how many reads support each
  * leak_bins.tsv    reads per fixed-size genome bin (--bin_size), for an ideogram-style plot
  * leak_summary.tsv where the kept reads map (human, EBV, other, unmapped) and how many reach each leak tier

leak_reads.tsv is the input of plot_leak_by_chromosome.py and plot_leak_ideogram.py.

  analysis/leak_regions.py --outdir out --samples HG02583 HG02922 --classifiers charon deacon nohuman
"""
import argparse
import csv
import os

from tables import read_sample_table

COLUMNS = ["read_id", "ref", "ref_name", "ref_start", "ref_end", "mapq", "divergence", "query_start", "query_end",
           "seq_length", "total_aligned_prop", "leak_tier"]


def ref_lengths(bed):
    """Contig -> length, from the human contigs BED file (--ref_bed)."""
    lengths = {}
    with open(bed) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 3 and not fields[0].startswith(("#", "track", "browser")):
                lengths[fields[0]] = int(fields[2])
    return lengths


def cluster(rows, dist):
    """Merge alignments (ref, start, end, read_id) into loci; rows are sorted by (ref, start)."""
    loci = []
    for ref, start, end, rid in sorted(rows):
        if loci and loci[-1]["ref"] == ref and start <= loci[-1]["end"] + dist:
            loci[-1]["end"] = max(loci[-1]["end"], end)
            loci[-1]["reads"].add(rid)
        else:
            loci.append({"ref": ref, "start": start, "end": end, "reads": {rid}})
    return loci


def destination(ref_name, unmapped):
    if unmapped:
        return "unmapped"
    if ref_name == "EBV":
        return "EBV"
    if ref_name in ("", "non-human") or ref_name != ref_name:
        return "other_contaminant"
    return "T2T"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="out", help="pipeline output directory")
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--classifiers", nargs="+", required=True)
    ap.add_argument("--ref_bed", default=os.path.join(os.path.dirname(__file__), "..", "resources", "T2T_ref.bed"),
                    help="the human contigs of the reference, for their lengths (default resources/T2T_ref.bed)")
    ap.add_argument("--min_tier", type=int, default=2, choices=[2, 3, 4], help="leak tier a read must reach")
    ap.add_argument("--results", default="results/leak_regions", help="where to write tables")
    ap.add_argument("--merge_dist", type=int, default=1000, help="merge alignments closer than this (bp)")
    ap.add_argument("--bin_size", type=int, default=1_000_000)
    args = ap.parse_args()
    os.makedirs(args.results, exist_ok=True)
    lengths = ref_lengths(args.ref_bed)

    outs = {name: open(os.path.join(args.results, f"leak_{name}.tsv"), "w", newline="")
            for name in ("reads", "loci", "bins", "summary")}
    rw, lw, bw, sw = (csv.writer(outs[n], delimiter="\t") for n in ("reads", "loci", "bins", "summary"))
    rw.writerow(["sample", "classifier", "read_id", "destination", "ref", "start", "end", "mapq",
                 "divergence", "aligned_len", "query_len", "aligned_frac", "leak_tier"])
    lw.writerow(["sample", "classifier", "ref", "start", "end", "span", "n_reads"])
    bw.writerow(["sample", "classifier", "ref", "ref_length", "bin_start", "n_reads"])
    sw.writerow(["sample", "classifier", "reads_kept", "unmapped", "T2T", "EBV", "other_contaminant",
                 "tier2", "tier3", "tier4", "min_tier"])

    for sample in args.samples:
        for clf in args.classifiers:
            df = read_sample_table(args.outdir, sample, clf, "leaks")
            if df is None:
                continue
            missing = [c for c in COLUMNS if c not in df.columns]
            if missing:
                print(f"skip {sample} {clf}: the leaks table has no {', '.join(missing)} (was --evaluate_microbial on?)")
                continue
            df = df[COLUMNS]
            unmapped = df["ref"].isna()
            dests = [destination(n, u) for n, u in zip(df["ref_name"].fillna(""), unmapped)]
            counts = {d: dests.count(d) for d in ("unmapped", "T2T", "EBV", "other_contaminant")}
            tiers = {t: int((df["leak_tier"] >= t).sum()) for t in (2, 3, 4)}
            sw.writerow([sample, clf, len(df), counts["unmapped"], counts["T2T"], counts["EBV"],
                         counts["other_contaminant"], tiers[2], tiers[3], tiers[4], args.min_tier])

            leaks = df[df["leak_tier"] >= args.min_tier]
            rows, bins = [], {}
            for r in leaks.itertuples(index=False):
                start, end = int(r.ref_start), int(r.ref_end)
                aligned = int(r.query_end - r.query_start)
                rw.writerow([sample, clf, r.read_id, "T2T", r.ref, start, end, int(r.mapq),
                             "" if r.divergence != r.divergence else r.divergence, aligned, int(r.seq_length),
                             round(aligned / r.seq_length, 3) if r.seq_length else "", int(r.leak_tier)])
                rows.append((r.ref, start, end, r.read_id))
                key = (r.ref, ((start + end) // 2) // args.bin_size * args.bin_size)
                bins[key] = bins.get(key, 0) + 1
            for l in cluster(rows, args.merge_dist):
                lw.writerow([sample, clf, l["ref"], l["start"], l["end"], l["end"] - l["start"] + 1, len(l["reads"])])
            for (ref, b), n in sorted(bins.items()):
                bw.writerow([sample, clf, ref, lengths.get(ref, ""), b, n])
            print(f"{sample} {clf}: {len(df)} kept reads, {len(leaks)} at tier >= {args.min_tier} "
                  f"(tier2={tiers[2]} tier3={tiers[3]} tier4={tiers[4]})")
    for f in outs.values():
        f.close()


if __name__ == "__main__":
    main()
