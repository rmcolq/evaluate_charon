#!/usr/bin/env python3
"""Investigate the reads Charon left uncalled (status U): they are held back, not released, and not discarded, so they
are mapped like the kept reads and a seeded stratified sample of them is BLASTed.

  strata: <out>, read_id<TAB>uncalled_stratum for each U read passing the evaluation filter (--min_eval_qual and
          --min_eval_length). pool_blast_queries.py samples --per_stratum of them per stratum (its --preset_strata).
  table:  <prefix>.parquet (or .csv.gz), one row per U read: Charon's scores (as in <sample>_<method>_scores),
          uncalled_reason, confidence_band, uncalled_stratum, and the per-read mapping and BLAST columns of the leak
          tables (map_state, the best human and non-human alignment, the BLAST hits and tests, passes_filter,
          blast_sampled, blast_stratum, annotation class); and <prefix>_strata.csv, the sizes of each stratum
          (n_uncalled: every U read in it; n_reads: the BLAST population, U reads passing the filter that are BLAST
          candidates; n_sampled, n_searched, n_failed), with the guard thresholds used.

Strata and the uncalled reason: charon_scores.py.

  uncalled.py strata --report S_charon.out --classifier charon --read_quals S.read_quals.tsv.gz --out S.charon_uncalled.strata.tsv
  uncalled.py table --sample S --classifier charon --report S_charon.out --sam S.charon_uncalled.microbial.sam \
      --blast_result S.charon_uncalled.results_blastn.txt --read_quals S.read_quals.tsv.gz --ref_bed T2T_ref.bed \
      --prefix S_charon_uncalled
"""
import argparse
import sys

import pandas as pd

import annotation_class
import charon_scores
import evaluate


def uncalled_reads(args):
    """Charon's report of the U reads, with read quals, the filter, uncalled_reason, confidence_band and stratum."""
    _, df = evaluate.load_output(args.report, args.classifier)
    df = df[df["status"] == "U"].drop_duplicates("read_id").reset_index(drop=True)
    quals = evaluate.load_read_quals(args.read_quals)
    df = evaluate.add_read_quals(df, quals)
    if quals is not None:
        df["passes_filter"] = evaluate.passes_eval_filter(df, args.min_eval_qual, args.min_eval_length) \
            .fillna(False).astype(bool)
    else:
        df["passes_filter"] = True
    guard = charon_scores.guard_thresholds("", args.paired, args.guard_compression, args.guard_unique_prop)
    df = charon_scores.add_scores(df, args.classifier, guard[0], guard[1], args.confidence_edges)
    return df, guard, quals is not None


def cmd_strata(args):
    df, _, _ = uncalled_reads(args)
    out = df.loc[df["uncalled_stratum"].notna(), ["read_id", "uncalled_stratum"]]
    out.to_csv(args.out, sep="\t", index=False, header=False)
    sys.stderr.write(f"{df.shape[0]} uncalled reads, {out.shape[0]} passing the filter\n")


def cmd_table(args):
    evaluate.human_contigs.update(evaluate.load_ref_bed(args.ref_bed))
    df, guard, have_quals = uncalled_reads(args)
    df["sample_id"] = args.sample
    df["classifier"] = args.classifier

    df = df.merge(evaluate.load_alignment_details([args.sam]), how="left", on="read_id")
    df = evaluate.add_map_state(df, args.min_aligned_prop, args.min_mapq, pd.Series(True, index=df.index))
    df = annotation_class.annotate(df, annotation_class.load_classes(args.annotation_classes))
    blast = evaluate.collapse_mates(evaluate.load_blast_info(args.blast_result), args.min_blast_cov,
                                    args.min_blast_pident, args.bitscore_ratio)
    df = df.merge(blast, how="left", on="read_id")
    for column in ["taxids", "names", "human_accs"]:
        df[column] = df[column].fillna("")
    for column in ["blast_human", "blast_failed", "blast_searched"]:
        df[column] = evaluate.as_bool(df[column])
    df["blast_nonhuman_run"] = df["blast_searched"] & args.blast_nonhuman
    evaluate.add_blast_tests(df, args.min_blast_cov, args.min_blast_pident, args.bitscore_ratio)
    df = evaluate.add_blast_scope(df, args.min_eval_qual, args.min_eval_length, have_quals)
    # passes_filter as computed above (add_blast_scope recomputes it the same way)
    evaluate.write_table(df, args.prefix)

    population = evaluate.blast_population(df, args.blast_unmapped, kept=pd.Series(True, index=df.index))
    rows = []
    for name in charon_scores.uncalled_strata(args.confidence_edges):
        in_stratum = df["uncalled_stratum"] == name
        in_population = in_stratum & population
        rows.append({"sample_id": args.sample, "classifier": args.classifier, "stratum": name,
                     "n_uncalled": int(in_stratum.sum()), "n_reads": int(in_population.sum()),
                     "n_sampled": int((in_population & df["blast_sampled"]).sum()),
                     "n_searched": int((in_population & evaluate.as_bool(df["blast_searched"])).sum()),
                     "n_failed": int((in_population & evaluate.as_bool(df["blast_failed"])).sum()),
                     "guard_compression": guard[0], "guard_unique_prop": guard[1]})
    pd.DataFrame(rows).to_csv(f"{args.prefix}_strata.csv", index=False)
    sys.stderr.write(f"{df.shape[0]} uncalled reads of {args.classifier}, "
                     f"{int(df['blast_sampled'].sum())} in the BLAST sample\n")


def add_common(p):
    p.add_argument("--report", required=True, help="Charon's report (as for evaluate.py -i)")
    p.add_argument("--classifier", required=True)
    p.add_argument("--read_quals", default=None)
    p.add_argument("--min_eval_qual", type=float, default=7)
    p.add_argument("--min_eval_length", type=int, default=140)
    p.add_argument("--guard_compression", type=float, default=None)
    p.add_argument("--guard_unique_prop", type=float, default=None)
    p.add_argument("--paired", action="store_true")
    p.add_argument("--confidence_edges", default="2,4,7")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("strata")
    add_common(s)
    s.add_argument("--out", required=True)
    t = sub.add_parser("table")
    add_common(t)
    t.add_argument("--sample", required=True)
    t.add_argument("--sam", required=True)
    t.add_argument("--blast_result", required=True)
    t.add_argument("--ref_bed", required=True)
    t.add_argument("--annotation_classes", default=None)
    t.add_argument("--blast_nonhuman", action="store_true")
    t.add_argument("--blast_unmapped", action="store_true")
    t.add_argument("--min_blast_cov", type=float, default=80)
    t.add_argument("--min_blast_pident", type=float, default=90)
    t.add_argument("--bitscore_ratio", type=float, default=1.1)
    t.add_argument("--min_aligned_prop", type=float, default=0.5)
    t.add_argument("--min_mapq", type=int, default=10)
    t.add_argument("--prefix", required=True)
    args = parser.parse_args()
    cmd_strata(args) if args.cmd == "strata" else cmd_table(args)


if __name__ == "__main__":
    main()
