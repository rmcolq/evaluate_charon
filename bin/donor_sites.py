#!/usr/bin/env python3
"""Donor-distinguishing sites of the reads a method may release: positions where a read agrees with its own donor's
assembly and differs from the reference.

Each read is aligned (minimap2 --cs, primary alignments) to the reference (T2T-CHM13), to each of the donor's two
haplotype assemblies and, optionally, to GRCh38. The donor alignment of a read is its primary alignment to the
haplotype with the higher alignment score (AS; hap1 on a tie). The read's own bases are the common
frame: a read base is a donor-distinguishing site against a reference if, in the read's primary alignment to that
reference, it is a substitution (read base != reference base) and, in its primary alignment to the donor, it is a match
(read base == donor base). Only substitutions are counted: indels are left out, as most nanopore errors are indels.
A sequencing error differs from both, so it is not a site; a donor variant read correctly differs from the reference
only. Bases aligned in both alignments (as matches or substitutions) are the bases compared.

Output: <out>.parquet (or .csv.gz), one row per read (pair: per mate, summed under the pair id; the sites of both mates
are listed), with read_id, sample_id, kept_by (from --kept_by: read<TAB>method lines), read_length, read_mean_q,
passes_filter, t2t_aln (contig name:pos), t2t_aln_identity, donor_hap (hap1/hap2), donor_aln_identity, and for each
reference (t2t, and grch38 with --grch38_sam): n_compared_<ref>, n_ref_diff_<ref> (substitutions among the compared
bases), n_donor_sites_<ref>, donor_sites_<ref> ("chr:pos:ref>alt;..." with the reference's 1-based coordinate and its
base, alt the read's base, both on the reference's forward strand).

  donor_sites.py --sample S --t2t_sam S.t2t.sam --hap1_sam S.hap1.sam --hap2_sam S.hap2.sam --grch38_sam S.grch38.sam \
      --kept_by S.kept_by.tsv --read_quals S.read_quals.tsv.gz --ref_bed T2T_ref.bed --out S_donor_sites
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

import evaluate

CS_OPS = re.compile(r"(:\d+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}\d+[a-z]{2}|=[A-Za-z]+)")
CIGAR_OPS = re.compile(r"(\d+)([MIDNSHP=X])")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def parse_cs(cs, ref_start):
    """Walk a cs tag from a 0-based reference start. Returns (matched query offsets, substitutions as
    (query offset, 0-based reference position, ref base, read base)); query offsets count from the first aligned base,
    on the reference's strand."""
    q, r = 0, ref_start
    matched, subs = [], []
    for op in CS_OPS.findall(cs):
        kind = op[0]
        if kind == ":":
            n = int(op[1:])
            matched.append((q, q + n))
            q += n
            r += n
        elif kind == "=":
            n = len(op) - 1
            matched.append((q, q + n))
            q += n
            r += n
        elif kind == "*":
            subs.append((q, r, op[1].upper(), op[2].upper()))
            q += 1
            r += 1
        elif kind == "+":
            q += len(op) - 1
        elif kind == "-":
            r += len(op) - 1
        elif kind == "~":
            r += int(re.search(r"\d+", op).group())
    return matched, subs


def primary_alignments(path, names=None):
    """{(read id, mate): alignment} of the primary records of a SAM: ref, ref name, pos, read length, strand, leading
    clip, cs, identity."""
    out = {}
    if path is None or not os.path.exists(path) or os.path.getsize(path) == 0:
        return out
    with open(path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                continue
            flag = int(fields[1])
            if flag & 0x904 or fields[2] == "*":
                continue
            cs = next((t[5:] for t in fields[11:] if t.startswith("cs:Z:")), None)
            if cs is None:
                continue
            ops = [(int(n), op) for n, op in CIGAR_OPS.findall(fields[5])]
            read_len = sum(n for n, op in ops if op in "MIS=XH")
            lead = ops[0][0] if ops and ops[0][1] in "SH" else 0
            columns = sum(n for n, op in ops if op in "MID=X")
            nm = next((t[5:] for t in fields[11:] if t.startswith("NM:i:")), None)
            score = next((t[5:] for t in fields[11:] if t.startswith("AS:i:")), None)
            name = re.sub(r"/[12]$", "", fields[0])
            mate = flag & 0xC0 or (1 if fields[0].endswith("/1") else 2 if fields[0].endswith("/2") else 0)
            out[(name, mate)] = {"ref": fields[2], "ref_name": (names or {}).get(fields[2], fields[2]),
                                 "pos": int(fields[3]), "read_len": read_len, "reverse": bool(flag & 0x10),
                                 "lead": lead, "cs": cs, "score": float(score) if score is not None else -1.0,
                                 "identity": 1 - float(nm) / columns if nm is not None and columns else np.nan}
    return out


def to_read(offset, aln):
    """A query offset of an alignment (on the reference's strand, from the first aligned base) as a position in the
    read as sequenced."""
    p = aln["lead"] + offset
    return aln["read_len"] - 1 - p if aln["reverse"] else p


def compare(ref_aln, donor_aln):
    """(bases compared, substitutions vs the reference among them, [donor-distinguishing sites as 'chr:pos:ref>alt'])."""
    length = ref_aln["read_len"]
    if donor_aln["read_len"] != length:
        return 0, 0, []
    ref_matched, ref_subs = parse_cs(ref_aln["cs"], ref_aln["pos"] - 1)
    donor_matched, donor_subs = parse_cs(donor_aln["cs"], donor_aln["pos"] - 1)
    in_ref = np.zeros(length, bool)
    for a, b in ref_matched:
        lo, hi = sorted((to_read(a, ref_aln), to_read(b - 1, ref_aln)))
        in_ref[lo:hi + 1] = True
    donor_match = np.zeros(length, bool)
    for a, b in donor_matched:
        lo, hi = sorted((to_read(a, donor_aln), to_read(b - 1, donor_aln)))
        donor_match[lo:hi + 1] = True
    donor_aligned = donor_match.copy()
    for q, _, _, _ in donor_subs:
        donor_aligned[to_read(q, donor_aln)] = True
    sub_pos = np.array([to_read(q, ref_aln) for q, _, _, _ in ref_subs], dtype=int)
    in_ref_any = in_ref.copy()
    in_ref_any[sub_pos] = True
    compared = int((in_ref_any & donor_aligned).sum())
    n_diff = int(donor_aligned[sub_pos].sum()) if len(sub_pos) else 0
    sites = [f"{ref_aln['ref_name']}:{r + 1}:{ref}>{alt}"
             for (q, r, ref, alt), p in zip(ref_subs, sub_pos) if donor_match[p]]
    return compared, n_diff, sites


def donor_alignments(hap_sams):
    """{(read, mate): the primary alignment to the haplotype with the higher AS, with its "hap"} from {hap: SAM}."""
    donor = {}
    for hap, path in hap_sams.items():
        for key, aln in primary_alignments(path).items():
            aln["hap"] = hap
            if key not in donor or aln["score"] > donor[key]["score"]:
                donor[key] = aln
    return donor


def site_table(sample, ref_sams, hap_sams, names=None):
    """One row per read (pair id), with the counts and sites against each reference in ref_sams ({label: path}), the
    donor alignment being the better of the haplotypes in hap_sams ({hap: path})."""
    donor = donor_alignments(hap_sams)
    refs = {label: primary_alignments(path, names if label == "t2t" else None) for label, path in ref_sams.items()}
    keys = set(donor) | {k for alns in refs.values() for k in alns}
    rows = {}
    for key in keys:
        name, _ = key
        row = rows.setdefault(name, {"read_id": name, "sample_id": sample, "donor_hap": None,
                                     "donor_aln_identity": np.nan, "t2t_aln": None, "t2t_aln_identity": np.nan})
        d = donor.get(key)
        if d is not None and row["donor_hap"] is None:
            row["donor_hap"] = d["hap"]
            row["donor_aln_identity"] = d["identity"]
        t = refs.get("t2t", {}).get(key)
        if t is not None and row["t2t_aln"] is None:
            row["t2t_aln"] = f"{t['ref_name']}:{t['pos']}"
            row["t2t_aln_identity"] = t["identity"]
        for label, alns in refs.items():
            a = alns.get(key)
            compared, diff, sites = compare(a, d) if a is not None and d is not None else (0, 0, [])
            row[f"n_compared_{label}"] = row.get(f"n_compared_{label}", 0) + compared
            row[f"n_ref_diff_{label}"] = row.get(f"n_ref_diff_{label}", 0) + diff
            row[f"n_donor_sites_{label}"] = row.get(f"n_donor_sites_{label}", 0) + len(sites)
            row[f"donor_sites_{label}"] = ";".join(filter(None, [row.get(f"donor_sites_{label}", ""), ";".join(sites)]))
    columns = ["read_id", "sample_id", "t2t_aln", "t2t_aln_identity", "donor_hap", "donor_aln_identity"] + \
        [f"{c}_{label}" for label in ref_sams for c in ("n_compared", "n_ref_diff", "n_donor_sites", "donor_sites")]
    return pd.DataFrame(list(rows.values()), columns=columns)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--t2t_sam", required=True)
    parser.add_argument("--hap1_sam", required=True)
    parser.add_argument("--hap2_sam", required=True)
    parser.add_argument("--grch38_sam", default=None)
    parser.add_argument("--kept_by", default=None, help="read id<TAB>method, one line per read and method")
    parser.add_argument("--read_quals", default=None)
    parser.add_argument("--ref_bed", required=True)
    parser.add_argument("--min_eval_qual", type=float, default=7)
    parser.add_argument("--min_eval_length", type=int, default=140)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    names = evaluate.load_ref_bed(args.ref_bed)
    ref_sams = {"t2t": args.t2t_sam}
    if args.grch38_sam and os.path.basename(args.grch38_sam) != "NO_FILE":
        ref_sams["grch38"] = args.grch38_sam
    df = site_table(args.sample, ref_sams, {"hap1": args.hap1_sam, "hap2": args.hap2_sam}, names)
    if args.kept_by and os.path.getsize(args.kept_by):
        kept = pd.read_csv(args.kept_by, sep="\t", header=None, names=["read_id", "method"], dtype=str)
        kept["read_id"] = kept["read_id"].str.replace(r"/[12]$", "", regex=True)
        kept = kept.groupby("read_id")["method"].agg(lambda m: ",".join(sorted(set(m)))).rename("kept_by")
        df = kept.reset_index().merge(df, how="left", on="read_id")
        df["sample_id"] = args.sample
    else:
        df.insert(2, "kept_by", None)
    quals = evaluate.load_read_quals(args.read_quals)
    df = evaluate.add_read_quals(df, quals)
    if quals is not None:
        df["passes_filter"] = evaluate.passes_eval_filter(df, args.min_eval_qual, args.min_eval_length) \
            .fillna(False).astype(bool)
    else:
        df["passes_filter"] = True
    for column in [c for c in df.columns if c.startswith(("n_compared_", "n_ref_diff_", "n_donor_sites_"))]:
        df[column] = df[column].fillna(0).astype(int)
    evaluate.write_table(df, args.out)
    label = "t2t"
    sys.stderr.write(f"{df.shape[0]} reads, {int((df[f'n_donor_sites_{label}'] > 0).sum())} with a donor-distinguishing "
                     f"site against T2T ({int(df[f'n_donor_sites_{label}'].sum())} sites)\n")


if __name__ == "__main__":
    main()
