#!/usr/bin/env python3
"""Human reads that a classifier called microbial but that do not map to the reference, so the leak tiers never BLAST
them: extract them for a BLAST search (main.nf --fasta_csv), then score what BLAST found. Needs a truth table, so it suits
the Hall et al. metagenomes.

  extract: reads with truth "human", called microbial and unmapped in each <sample>_<classifier>_leaks table
           (.parquet or .csv.gz) -> <outdir>/<classifier>.fasta and <outdir>/queries.csv (the --fasta_csv for main.nf)
  score:   for each <sample>.<classifier>.results_blastn.txt, how many of those reads have a human hit passing the tier 3
           coverage and identity thresholds, and how many of those pass tier 4 (human bitscore >= ratio x non-human)

  unmapped_human_reads.py extract --leaks run/artificial_ont/artificial_ont_*_leaks.parquet \\
      --truth read2truth.ont.tsv --fastq all.ont.fq.gz --sample unmapped_human --outdir unmapped_human
  nextflow run main.nf -profile docker --fasta_csv unmapped_human/queries.csv --blast_db /db/blast/core_nt \\
      --blast_human_db /db/blast/human_genome --read_type ont --outdir unmapped_human/blast_out
  unmapped_human_reads.py score --results unmapped_human/blast_out/unmapped_human/blast/*.results_blastn.txt \\
      --read_type ont
"""
import argparse
import gzip
import os
import sys

from tables import read_table


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def extract(args):
    human = set()
    with open_text(args.truth) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[1] == "human":
                human.add(fields[0])
    wanted = {}  # read id -> classifiers
    classifiers = []
    for path in args.leaks:
        df = read_table(path, columns=["read_id", "classifier", "classification", "unmapped"])
        if df.empty:
            continue
        classifier = str(df["classifier"].iloc[0])
        unmapped = df["unmapped"].astype(str).str.lower() == "true"
        hits = df[(df["classification"] == "microbial") & unmapped & df["read_id"].astype(str).isin(human)]
        for read_id in hits["read_id"].astype(str):
            wanted.setdefault(read_id, []).append(classifier)
        classifiers.append(classifier)
        print(f"{classifier}: {len(hits)} human reads called microbial and unmapped", file=sys.stderr)
    os.makedirs(args.outdir, exist_ok=True)
    outs = {c: open(os.path.join(args.outdir, f"{c}.fasta"), "w") for c in classifiers}
    found = set()
    for fastq in args.fastq:
        with open_text(fastq) as f:
            while len(found) < len(wanted):
                header = f.readline()
                if not header:
                    break
                seq = f.readline().rstrip("\n")
                f.readline()
                f.readline()
                read_id = header[1:].split()[0]
                if read_id in wanted and read_id not in found:
                    found.add(read_id)
                    for c in wanted[read_id]:
                        outs[c].write(f">{read_id}\n{seq}\n")
    for out in outs.values():
        out.close()
    missing = len(wanted) - len(found)
    if missing:
        print(f"warning: {missing} reads not found in {' '.join(args.fastq)}", file=sys.stderr)
    with open(os.path.join(args.outdir, "queries.csv"), "w") as f:
        f.write("sample,label,fasta\n")
        for c in classifiers:
            f.write(f"{args.sample},{c},{os.path.abspath(os.path.join(args.outdir, c + '.fasta'))}\n")
    print(f"wrote {len(found)} reads and {os.path.join(args.outdir, 'queries.csv')}", file=sys.stderr)


def score(args):
    # the pipeline's defaults (bin/evaluate.py, conf/params.config)
    min_cov = args.min_cov if args.min_cov is not None else (80 if args.read_type == "illumina" else 50)
    min_pident = args.min_pident if args.min_pident is not None else (90 if args.read_type == "illumina" else 70)
    print("\t".join(["results", "reads", "failed", "any_hit", "human_hit", "tier3_like", "tier4_like"]))
    for path in args.results:
        reads = {}
        for line in open(path):
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "failed":
                reads.setdefault(fields[1], {"failed": True})
                continue
            if fields[0] == "searched":
                reads.setdefault(fields[1], {"failed": False})
                continue
            search, qseqid, staxids = fields[0], fields[1], fields[4]
            bitscore, pident, qcov = float(fields[10]), float(fields[8]), float(fields[11])
            r = reads.setdefault(qseqid, {"failed": False})
            is_human = search == "human" or "9606" in staxids.split(";")
            key = "human" if is_human else "nonhuman"
            if bitscore > r.get(key, (-1,))[0]:
                r[key] = (bitscore, qcov, pident)
        n = len(reads)
        failed = sum(r["failed"] for r in reads.values())
        any_hit = sum(("human" in r or "nonhuman" in r) for r in reads.values())
        human_hit = sum("human" in r for r in reads.values())
        t3 = [r for r in reads.values() if "human" in r and r["human"][1] >= min_cov and r["human"][2] >= min_pident]
        t4 = [r for r in t3 if "nonhuman" not in r or r["human"][0] >= args.bitscore_ratio * r["nonhuman"][0]]
        print("\t".join(map(str, [os.path.basename(path), n, failed, any_hit, human_hit, len(t3), len(t4)])))
    print(f"(reads: searched or failed; tier3_like: best human hit >= {min_cov}% coverage and {min_pident}% identity; "
          f"tier4_like: and human bitscore >= {args.bitscore_ratio} x best non-human. A searched read with no hit at all "
          f"counts in reads but not any_hit.)", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--leaks", nargs="+", required=True, help="<sample>_<classifier>_leaks.parquet (or .csv.gz) files")
    e.add_argument("--truth", required=True, help="read2truth TSV: read id, source ('human' for human reads)")
    e.add_argument("--fastq", nargs="+", required=True, help="FASTQ files (optionally gzipped) holding the reads, e.g. the sample's input")
    e.add_argument("--sample", default="unmapped_human", help="sample name for the BLAST run")
    e.add_argument("--outdir", required=True)
    s = sub.add_parser("score")
    s.add_argument("--results", nargs="+", required=True, help="*.results_blastn.txt from main.nf --fasta_csv")
    s.add_argument("--read_type", default="ont", choices=["ont", "illumina"])
    s.add_argument("--min_cov", type=float)
    s.add_argument("--min_pident", type=float)
    s.add_argument("--bitscore_ratio", type=float, default=1.1)
    args = parser.parse_args()
    if args.command == "extract":
        extract(args)
    else:
        score(args)


if __name__ == "__main__":
    main()
