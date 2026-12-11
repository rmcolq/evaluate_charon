#!/usr/bin/env python
"""Investigate the reads whose truth is not human but which a method did not keep (removed as human, left unclassified
or filtered out), for the samples with a truth table (samplesheet column truth). The kept reads are investigated by
evaluate.py; these reads are not otherwise mapped (only a sample of the host reads is) or BLASTed.

  ids:   the reads of one method's report with non-human truth that the method did not keep, one id per line
  table: <prefix>.parquet (or .csv.gz) of those reads of a sample, with the per-read columns of the leak tables
         (map_state, the best human and non-human alignment, the BLAST columns and tests, passes_filter,
         blast_sampled, ...), their truth label and not_kept_by (the methods that did not keep them); and
         <prefix>_strata.csv, the stratum sizes of their BLAST sample

The truth table is read_id<TAB>label, without a header (a curated table, e.g. read2truth.ont.curated.tsv, works the
same way); a label in --human_labels is human, any other is not. A /1 or /2 suffix is dropped from ids.

  truth_check.py ids --report S_charon.out --classifier charon --truth read2truth.ont.tsv --out S.charon.truth_ids.txt
  truth_check.py table --sample S --ids S.charon.truth_ids.txt S.deacon.truth_ids.txt --truth read2truth.ont.tsv \
      --sam S.truth_check.microbial.sam --blast_result S.truth_check.results_blastn.txt --read_quals S.read_quals.tsv.gz \
      --ref_bed T2T_ref.bed --prefix S_truth_check
"""
import argparse
import os
import sys

import pandas as pd

import annotation_class
import evaluate


def load_truth(path, human_labels):
    truth = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["read_id", "truth"], dtype=str)
    truth["read_id"] = truth["read_id"].str.replace(r"/[12]$", "", regex=True)
    truth = truth.drop_duplicates("read_id")
    truth["truth_human"] = truth["truth"].isin(human_labels)
    return truth


def not_kept_ids(report, classifier, truth):
    """Read ids with non-human truth in a method's report that it did not keep (classification other than microbial:
    human, unclassified, or Charon's filtered F reads)."""
    _, calls = evaluate.load_output(report, classifier)
    nonhuman = set(truth.loc[~truth["truth_human"], "read_id"])
    out = calls[(calls["classification"] != "microbial") & calls["read_id"].isin(nonhuman)]
    return list(dict.fromkeys(out["read_id"]))


def cmd_ids(args):
    truth = load_truth(args.truth, set(args.human_labels))
    ids = not_kept_ids(args.report, args.classifier, truth)
    with open(args.out, "w") as out:
        for read_id in ids:
            out.write(f"{read_id}\t{args.classifier}\n")
    sys.stderr.write(f"{len(ids)} reads with non-human truth not kept by {args.classifier}\n")


def cmd_table(args):
    evaluate.human_contigs.update(evaluate.load_ref_bed(args.ref_bed))
    truth = load_truth(args.truth, set(args.human_labels))
    rows = []
    for path in args.ids:
        if os.path.getsize(path):
            rows.append(pd.read_csv(path, sep="\t", header=None, names=["read_id", "method"], dtype=str))
    ids = pd.concat(rows) if rows else pd.DataFrame(columns=["read_id", "method"])
    df = ids.groupby("read_id", sort=False)["method"].agg(lambda m: ",".join(sorted(set(m)))) \
        .rename("not_kept_by").reset_index()
    df = df.merge(truth[["read_id", "truth"]], how="left", on="read_id")
    df.insert(1, "sample_id", args.sample)

    df = df.merge(evaluate.load_alignment_details([args.sam]), how="left", on="read_id")
    mapped = pd.Series(True, index=df.index)
    df = evaluate.add_map_state(df, args.min_aligned_prop, args.min_mapq, mapped)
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
    quals = evaluate.load_read_quals(args.read_quals)
    df = evaluate.add_read_quals(df, quals)
    df = evaluate.add_blast_scope(df, args.min_eval_qual, args.min_eval_length, quals is not None)

    evaluate.write_table(df, args.prefix)
    evaluate.write_strata(df, args.prefix, args.sample, "truth_check", args.min_eval_qual, args.min_eval_length,
                          args.blast_unmapped, kept=pd.Series(True, index=df.index))
    sys.stderr.write(f"{df.shape[0]} reads with non-human truth not kept by at least one method\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("ids")
    i.add_argument("--report", required=True, help="the method's report (as for evaluate.py -i)")
    i.add_argument("--classifier", required=True)
    i.add_argument("--truth", required=True)
    i.add_argument("--human_labels", nargs="+", default=["human"])
    i.add_argument("--out", required=True)
    t = sub.add_parser("table")
    t.add_argument("--sample", required=True)
    t.add_argument("--ids", nargs="*", default=[], help="the ids files of every method of the sample")
    t.add_argument("--truth", required=True)
    t.add_argument("--human_labels", nargs="+", default=["human"])
    t.add_argument("--sam", required=True)
    t.add_argument("--blast_result", required=True)
    t.add_argument("--read_quals", default=None)
    t.add_argument("--ref_bed", required=True)
    t.add_argument("--blast_nonhuman", action="store_true")
    t.add_argument("--blast_unmapped", action="store_true")
    t.add_argument("--min_blast_cov", type=float, default=80)
    t.add_argument("--min_blast_pident", type=float, default=90)
    t.add_argument("--bitscore_ratio", type=float, default=1.1)
    t.add_argument("--min_aligned_prop", type=float, default=0.5)
    t.add_argument("--min_mapq", type=int, default=10)
    t.add_argument("--min_eval_qual", type=float, default=7)
    t.add_argument("--min_eval_length", type=int, default=140)
    t.add_argument("--annotation_classes", default=None)
    t.add_argument("--prefix", required=True)
    args = parser.parse_args()
    cmd_ids(args) if args.cmd == "ids" else cmd_table(args)


if __name__ == "__main__":
    main()
