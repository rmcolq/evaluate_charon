#!/usr/bin/env python
import sys
import os
import argparse
from datetime import datetime
import csv
from pathlib import Path
import pandas as pd
import numpy as np
from simplesam import Reader
import re
from collections import defaultdict

ebv_accs = ["NC_007605.1","NC_009334.1"]
# The human contigs of the mapping reference (--ref_bed): accession -> short name, e.g. "chr1" or "chrM". A read mapped
# anywhere else (EBV, fungi, Mycoplasma, ...) is not human.
human_contigs = {}

def load_ref_bed(path):
    """Accession -> short name for each contig of a BED file of the human contigs (name in column 4)."""
    contigs = {}
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if not fields[0] or fields[0].startswith(("#", "track", "browser")):
                continue
            name = fields[3] if len(fields) > 3 else fields[0]
            chrom = re.search(r"chromosome (\w+)", name)
            contigs[fields[0]] = f"chr{chrom.group(1)}" if chrom else ("chrM" if "mitochondri" in name else fields[0])
    return contigs

def ref_name(ref):
    if ref in human_contigs:
        return human_contigs[ref]
    if ref in ebv_accs:
        return "EBV"
    return "non-human"

def is_human_ref(refs):
    """Whether each reference of a Series is a human contig (NaN, i.e. unmapped, is not)."""
    return refs.isin(set(human_contigs))

MAP_COLUMNS = ["read_id","ref","ref_name","pos","ref_start","ref_end","mapped_length","mismatches","identity","divergence","seq_length","mapped_prop","mates_mapped",
               "mapq","strand","query_start","query_end","n_supplementary","supp_aligned_length","total_aligned_prop"]

CIGAR_OPS = re.compile(r"(\d+)([MIDNSHP=X])")

def cigar_summary(cigar):
    """Return (clip_left, clip_right, aligned_query_length) for a CIGAR string. Soft and hard clips count as clipped;
    the aligned query length is the part of the read in the alignment (M, I, = and X)."""
    ops = [(int(n), op) for n, op in CIGAR_OPS.findall(cigar or "")]
    if not ops:
        return 0, 0, 0
    clip_left = ops[0][0] if ops[0][1] in "SH" else 0
    clip_right = ops[-1][0] if ops[-1][1] in "SH" and len(ops) > 1 else 0
    aligned = sum(n for n, op in ops if op in "MI=X")
    return clip_left, clip_right, aligned

def load_map_info_from_sam(sam):
    # One entry per read name. For paired reads both mates share a name, and the pair is described by the
    # mate with the longer alignment; mates_mapped says how many of the pair mapped.
    best = {}
    sys.stderr.write("LOAD MAP INFO FROM: " + sam + "\n")
    if (os.path.getsize(sam) > 0):
        # supplementary alignments (the other pieces of a read which maps in parts, e.g. a chimera) are not
        # reported as the read's mapping, but are counted: how many there are and how much of the read they cover.
        # They are kept per mate (flags 0x40 / 0x80; 0 for a single-end read), so that a pair's aligned fraction only
        # adds the pieces of the mate it is described by.
        supplementary = defaultdict(lambda: [0, 0])
        in_file = open(sam, 'r')
        in_sam = Reader(in_file)
        for x in in_sam:
            read_id, status, ref, pos, ref_coords, mapped_length = x.qname, x.flag, x.rname, x.pos, x.coords, len(x)
            mate = status & 0xC0
            # skip unmapped (0x4), secondary (0x100) and supplementary (0x800) alignments. For single-end reads
            # that leaves flags 0 and 16, as before; for pairs it keeps the primary alignment of each mate.
            if status & 0x800 and not status & 0x104:
                supp_aligned = cigar_summary(x.cigar)[2]
                supplementary[(read_id, mate)][0] += 1
                supplementary[(read_id, mate)][1] += supp_aligned
                continue
            if status & 0x904:
                continue
            mismatches, divergence =  x.tags["NM"], x.tags["de"]
            entry={"read_id": read_id, "ref": ref, "ref_name":ref_name(ref), "pos":pos, "ref_start":ref_coords[0], "ref_end":ref_coords[-1], "mapped_length":int(mapped_length), "mismatches": int(mismatches), "identity": 1-(float(mismatches)/float(mapped_length)), "divergence":float(divergence)}
            entry["seq_length"] = len(x.seq)
            entry["mapped_prop"] = entry["mapped_length"] / entry["seq_length"]
            entry["mates_mapped"] = 1
            clip_left, clip_right, aligned = cigar_summary(x.cigar)
            entry["mapq"] = int(x.mapq)
            entry["strand"] = "-" if status & 0x10 else "+"
            # where the aligned part sits in the read, counted from the start of the read as sequenced (the CIGAR of a
            # reverse strand alignment runs the other way)
            entry["query_start"] = clip_right if status & 0x10 else clip_left
            entry["query_end"] = entry["query_start"] + aligned
            entry["_mate"] = mate
            if read_id in best:
                other = best[read_id]
                if entry["mapped_length"] > other["mapped_length"]:
                    entry["mates_mapped"] = other["mates_mapped"] + 1
                    best[read_id] = entry
                else:
                    other["mates_mapped"] += 1
            else:
                best[read_id] = entry
            if len(best) % 10000 == 0:
                sys.stderr.write("Processed " + str(len(best)) + "\n")
        in_file.close()
        for read_id, entry in best.items():
            n_supp, supp_aligned = supplementary.get((read_id, entry.pop("_mate")), (0, 0))
            entry["n_supplementary"] = n_supp
            entry["supp_aligned_length"] = supp_aligned
            entry["total_aligned_prop"] = (entry["query_end"] - entry["query_start"] + supp_aligned) / entry["seq_length"]
        # a SAM with a header but no alignments still needs the columns
        df = pd.DataFrame(list(best.values()), columns=MAP_COLUMNS)
    else:
        df = pd.DataFrame(columns=MAP_COLUMNS)
    sys.stderr.write("Found " + str(df.shape)  + " entries\n")
    return df

BLAST_COLUMNS = ["read_id", "taxids", "names", "human_accs", "blast_human", "pident", "top_hit",
                 "human_bitscore", "human_qcov", "human_pident", "nonhuman_bitscore", "nonhuman_qcov",
                 "nonhuman_pident", "nonhuman_taxid", "nonhuman_name", "blast_nonhuman_run", "blast_failed",
                 "blast_searched"]

def as_bool(values):
    """A True/False column with missing values (from a left join) as False, without pandas' deprecated downcasting of
    object columns in fillna."""
    return values.eq(True)

def is_human_hit(staxids):
    return "9606" in staxids.split(";")

def parse_blast_line(line):
    """Return (hit_set, fields) where hit_set is 'all', 'nonhuman' or 'human' (a human genome database) and fields are
    qseqid, sacc, sscinames, staxids, sstart, send, evalue, pident, length, bitscore, qcovs."""
    parts = line.rstrip("\n").split("\t")
    if len(parts) != 12:
        raise ValueError(f"Unexpected number of BLAST columns ({len(parts)}): {line}")
    return parts[0], parts[1:]

def add_taxon(entry, seen, qseqid, staxids, sscinames, pident):
    """Add a hit's taxon to the read's taxa: the first hit, then all taxa hit with at least 90% identity.
    Return whether it was added."""
    if f"{qseqid}_{staxids}" in seen:
        return False
    seen.add(f"{qseqid}_{staxids}")
    if entry["top_hit"] is None:
        entry["top_hit"] = staxids
    if pident < 90 and len(entry["taxids"]) > 0:
        return False
    if staxids not in entry["taxids"]:
        entry["taxids"].append(staxids)
        entry["names"].append(sscinames)
        return True
    return False

def load_blast_info(blast_results):
    sys.stderr.write("LOAD BLAST INFO FROM: " + blast_results + "\n")
    if (os.path.getsize(blast_results) == 0):
        df = pd.DataFrame(columns=BLAST_COLUMNS)
        sys.stderr.write("Found " + str(df.shape)  + " entries\n")
        return df

    details = {}
    seen = set()
    failed_ids = set()
    searched_ids = set()
    with open(blast_results, 'r') as f:
        for line in f:
            if len(line.strip())==0:
                continue
            if line.startswith("failed\t"):
                # the read could not be searched (e.g. a remote BLAST kept failing), so it has no BLAST result
                failed_ids.add(line.rstrip("\n").split("\t")[1])
                continue
            if line.startswith("searched\t"):
                # the search of this read finished, whether or not it had hits
                searched_ids.add(line.rstrip("\n").split("\t")[1])
                continue
            hit_set, parts = parse_blast_line(line)
            qseqid,sacc,sscinames,staxids,sstart,send,evalue,pident,length,bitscore,qcovs = parts
            pident, bitscore, qcovs = float(pident), float(bitscore), float(qcovs)
            entry = details.setdefault(qseqid, {"read_id":qseqid, "taxids":[], "names":[], "human_accs":[], "blast_human":False,
                        "pident":0, "top_hit":None, "human_bitscore":np.nan, "human_qcov":np.nan, "human_pident":np.nan,
                        "nonhuman_bitscore":np.nan, "nonhuman_qcov":np.nan, "nonhuman_pident":np.nan,
                        "nonhuman_taxid":None, "nonhuman_name":None})
            # hits from the human genome database (--blast_human_db) are human, whatever their taxid column says
            human = hit_set == "human" or is_human_hit(staxids)

            # best hit by bitscore, human and non-human separately (blast output order is not by bitscore)
            if human:
                if not bitscore <= entry["human_bitscore"]:
                    entry["human_bitscore"], entry["human_qcov"], entry["human_pident"] = bitscore, qcovs, pident
            elif not bitscore <= entry["nonhuman_bitscore"]:
                entry["nonhuman_bitscore"], entry["nonhuman_qcov"], entry["nonhuman_pident"] = bitscore, qcovs, pident
                entry["nonhuman_taxid"], entry["nonhuman_name"] = staxids, sscinames

            if hit_set == "human":
                entry["blast_human"] = True
                entry["human_accs"].append(f"{sacc}:{sstart}-{send}")
                entry["pident"] = max(entry["pident"], pident)
                continue

            # summary of the taxa hit (first hit, then all taxa with at least 90% identity), from the unfiltered
            # search; without one (a --blast_human_db run skips it) from the non-human search, see below
            if hit_set == "nonhuman":
                entry.setdefault("_nonhuman_lines", []).append((staxids, sscinames, pident))
                continue
            entry["_all_run"] = True
            if add_taxon(entry, seen, qseqid, staxids, sscinames, pident) and human:
                entry["blast_human"] = True
                entry["human_accs"].append(f"{sacc}:{sstart}-{send}")
                entry["pident"] = pident
    for read_id in (failed_ids | searched_ids) - set(details):
        details[read_id] = {"read_id":read_id, "taxids":[], "names":[], "human_accs":[], "blast_human":False,
                        "pident":0, "top_hit":None, "human_bitscore":np.nan, "human_qcov":np.nan, "human_pident":np.nan,
                        "nonhuman_bitscore":np.nan, "nonhuman_qcov":np.nan, "nonhuman_pident":np.nan,
                        "nonhuman_taxid":None, "nonhuman_name":None}
    for entry in details.values():
        nonhuman_lines = entry.pop("_nonhuman_lines", [])
        if not entry.pop("_all_run", False):
            # no unfiltered search: the taxa are the non-human hits plus human, and the top hit whichever scored higher
            if entry["blast_human"]:
                entry["taxids"].append("9606")
                entry["names"].append("Homo sapiens")
            for staxids, sscinames, pident in nonhuman_lines:
                add_taxon(entry, seen, entry["read_id"], staxids, sscinames, pident)
            if entry["blast_human"] and not entry["human_bitscore"] < entry["nonhuman_bitscore"]:
                entry["top_hit"] = "9606"
            elif entry["nonhuman_taxid"] is not None:
                entry["top_hit"] = entry["nonhuman_taxid"]
        entry["blast_failed"] = entry["read_id"] in failed_ids
        entry["blast_searched"] = entry["read_id"] in searched_ids
        entry["taxids"] = ";".join(sorted(set(entry["taxids"])))
        entry["names"] = ";".join(sorted(set(entry["names"])))
        entry["human_accs"] = ";".join(sorted(set(entry["human_accs"])))
    df = pd.DataFrame(details.values(), columns=BLAST_COLUMNS)
    sys.stderr.write("Found " + str(df.shape)  + " entries\n")
    return df


def collapse_mates(blast_df, min_blast_cov, min_blast_pident, bitscore_ratio):
    """Both mates of a pair are searched, as read_id/1 and read_id/2. Keep one row per pair: the mate which is most
    clearly human by the leak tier tests (human-specific, then a good human hit, then any human hit, then the higher
    human bitscore), and a searched mate over one whose search failed. The pair counts as failed only if every mate
    failed. Single-end reads have one row each and are unchanged."""
    if blast_df.empty:
        return blast_df
    df = blast_df.copy()
    df["pair_id"] = df["read_id"].astype(str).str.replace(r"/[12]$", "", regex=True)
    if df["pair_id"].is_unique and (df["pair_id"] == df["read_id"]).all():
        return blast_df
    human = as_bool(df["blast_human"])
    good = human & (df["human_qcov"] >= min_blast_cov) & (df["human_pident"] >= min_blast_pident)
    specific = good & (df["nonhuman_bitscore"].isna() | (df["human_bitscore"] >= bitscore_ratio * df["nonhuman_bitscore"]))
    df["_searched"] = ~as_bool(df["blast_failed"])
    df["_specific"], df["_good"], df["_human"] = specific, good, human
    df["_bitscore"] = df["human_bitscore"].fillna(-1)
    all_failed = ~df.groupby("pair_id")["_searched"].transform("any")
    df["blast_failed"] = all_failed
    # a pair was searched if either mate was
    df["blast_searched"] = df.groupby("pair_id")["blast_searched"].transform(lambda s: as_bool(s).any())
    df = df.sort_values(["_searched", "_specific", "_good", "_human", "_bitscore"], ascending=False, kind="stable")
    df = df.drop_duplicates("pair_id", keep="first")
    df["read_id"] = df["pair_id"]
    return df[blast_df.columns].reset_index(drop=True)


def load_both_sam(host_sam, microbial_sam):
    host_df = load_map_info_from_sam(host_sam)
    microbial_df = load_map_info_from_sam(microbial_sam)
    host_df.drop(host_df[host_df.read_id.isin(microbial_df.read_id)].index, inplace=True)
    sys.stderr.write("COMBINE DATAFRAMES\n")
    # empty tables (e.g. no host mapping) are left out: concatenating them is deprecated in pandas
    frames = [df for df in (host_df, microbial_df) if not df.empty]
    if not frames:
        return pd.DataFrame(columns=MAP_COLUMNS)
    return pd.concat(frames, ignore_index=True)

def load_sampled_ids(path):
    """Read ids of the host reads which were mapped, one per line. None (no file given) means no sampling information,
    and all host reads are treated as sampled. An empty file is an empty set: no host read was sampled (e.g. a random
    sample of about --host_eval_reads which came out empty), so none is counted as mapped or unmapped."""
    if path is None:
        return None
    with open(path) as f:
        ids = {line.strip() for line in f if line.strip()}
    sys.stderr.write("Host reads sampled for mapping: " + str(len(ids)) + "\n")
    return ids

CHARON_COLUMNS = ["status", "read_id", "classification", "length", "num_hashes", "mean_quality", "confidence", "compression"]

def load_charon_output(path, classifier="charon"):
    sys.stderr.write("LOAD CHARON OUTPUT from " + path + "\n")
    # one row per read; the last column holds "category:num_hits:prop_hits:prop_unique_hits:probability" for each
    # category, separated by spaces (empty for reads which were not classified)
    raw = pd.read_csv(path, sep="\t", index_col=False, header=None, dtype={1: str})
    df = raw.iloc[:, :len(CHARON_COLUMNS)].copy()
    df.columns = CHARON_COLUMNS
    details = raw[len(CHARON_COLUMNS)] if raw.shape[1] > len(CHARON_COLUMNS) else pd.Series("", index=raw.index)
    parts = details.fillna("").astype(str).str.split(" ").explode()
    parts = parts[parts.str.count(":") == 4]
    if not parts.empty:
        fields = parts.str.split(":", expand=True)
        fields.columns = ["category", "num_hits", "prop", "unique_prop", "prob"]
        categories = list(dict.fromkeys(fields["category"]))
        wide = fields.set_index("category", append=True).unstack("category")
        for category in categories:
            df[f"p_{category}"] = wide[("prob", category)].astype(float)
            num_hits = wide[("num_hits", category)]
            df[f"{category}_num_hits"] = num_hits.astype(int) if num_hits.notna().all() else num_hits.astype(float)
            df[f"{category}_prop"] = wide[("prop", category)].astype(float)
            df[f"{category}_unique_prop"] = wide[("unique_prop", category)].astype(float)
    # Reads removed before classification (too short, or too low quality) have status F. They are in the table so
    # that every input read is accounted for, but they were never classified and have no compression, so keep them
    # out of the host/microbial/unclassified counts and of the distributions the other reads are compared to.
    classified = df["status"] != "F"
    # With a host-only index (Charon v1.1.9 or later) the reads kept are those called non_host: count them as microbial.
    # The rest are unclassified (U), as for the full index.
    df.loc[(df["status"] == "C") & (df["classification"] == "non_host"), "classification"] = "microbial"
    df[classifier] = df["classification"].fillna("unclassified")
    df.loc[~classified, classifier] = "filtered"
    df['classification'] = df['classification'].fillna("")

    for column in ["mean_quality", "length", "compression"]:
        m = df.loc[classified, column].mean()
        sd = df.loc[classified, column].std()
        df[f"{column}_num_stds"] = (df[column]-m)/sd
    return df

def load_tsv_output(path, classifier):
    sys.stderr.write("LOAD TSV OUTPUT from " + path + "\n")
    entries = []
    with open(path, newline='') as csvfile:
        reader = csv.DictReader(csvfile, delimiter="\t")
        for row in reader:
            entry = {"status":"C", "read_id":row["read_id"], "classification": row["classification"]}
            entries.append(entry)
    df =  pd.DataFrame(entries)
    df[classifier] = df["classification"].fillna("unclassified")

    return df

def load_output(path, classifier):
    if classifier.startswith("charon"):
        df = load_charon_output(path, classifier)
    else:
        df = load_tsv_output(path, classifier)
    # A pair is reported under the id of one mate, with /1 or /2 at the end. minimap2 drops that suffix in the SAM
    # and the sampled host ids are written without it, so drop it here too, or no mapping result would join.
    df["read_id"] = df["read_id"].astype(str).str.replace(r"/[12]$", "", regex=True)
    return classifier, df
    

def add_host_counts_to_summary(df, summary, classifier, prefix, host_mapped=True):
    df_host = df[df["classification"] == "human"]
    if not host_mapped:
        # Host reads were not mapped (--evaluate_host off), so there is no mapping result to report: every host
        # read would show as unmapped. Leave the mapping columns empty instead of reporting that.
        for name in ["sampled", "not_sampled", "unmapped", "map_ebv", "map_host"]:
            summary[f"num_host_{name}_{classifier}"] = None
        for name in ["unmapped", "map_ebv", "map_host"]:
            summary[f"prop_host_{name}_{classifier}"] = None
        df_host.iloc[0:0].to_csv(Path(f"{prefix}_host_data.csv"), index=False)
        return

    # Only a sample of the host reads may have been mapped (--host_eval_reads). Reads which were not
    # sampled have no mapping result, so they must not be counted as unmapped.
    if "host_sampled" in df_host.columns:
        df_host = df_host[df_host["host_sampled"].astype(bool)]
    summary[f"num_host_sampled_{classifier}"] = df_host.shape[0]
    summary[f"num_host_not_sampled_{classifier}"] = summary[f"num_host_{classifier}"] - df_host.shape[0]
    host_total = df_host.shape[0]

    #5. Of the host reads, what proportion map back to the host reference genome, or EBV (minimap2 T2T+EBV)?
    host_unmapped_df = df_host[df_host["unmapped"] == True]
    summary[f"num_host_unmapped_{classifier}"] = host_unmapped_df.shape[0]
    df_host = df_host[df_host["unmapped"] == False]

    host_ebv_df = df_host[df_host["ref"].isin(ebv_accs)]
    summary[f"num_host_map_ebv_{classifier}"] = host_ebv_df.shape[0]

    host_host_df = df_host[is_human_ref(df_host["ref"])]
    summary[f"num_host_map_host_{classifier}"] = host_host_df.shape[0]

    if host_total > 0:
        summary[f"prop_host_unmapped_{classifier}"] = summary[f"num_host_unmapped_{classifier}"]/host_total
        summary[f"prop_host_map_ebv_{classifier}"] = summary[f"num_host_map_ebv_{classifier}"]/host_total
        summary[f"prop_host_map_host_{classifier}"] = summary[f"num_host_map_host_{classifier}"]/host_total
    else:
        # no host reads were mapped, so the proportions are undefined
        summary[f"prop_host_unmapped_{classifier}"] = None
        summary[f"prop_host_map_ebv_{classifier}"] = None
        summary[f"prop_host_map_host_{classifier}"] = None

    data_file = Path(f"{prefix}_host_data.csv")
    host_host_df.to_csv(data_file, index=False)
    return

def add_microbial_counts_to_summary(df, summary, classifier, prefix, microbial_mapped=True):
    df_microbial = df[df["classification"] == "microbial"]
    microbial_total = df_microbial.shape[0]
    if not microbial_mapped:
        # Microbial reads were not mapped or BLASTed (--evaluate_microbial off), so there is no result to report:
        # every microbial read would show as unmapped. Leave the mapping columns empty instead of reporting that.
        for name in ["unmapped", "map_ebv", "map_host"]:
            summary[f"num_microbial_{name}_{classifier}"] = None
            summary[f"prop_microbial_{name}_{classifier}"] = None
        summary[f"num_microbial_map_host_blast_failed_{classifier}"] = None
        empty = df_microbial.iloc[0:0]
        empty.to_csv(Path(f"{prefix}_microbial_data.csv"), index=False)
        return empty

    #6. Of the microbial reads, what proportion map back to the host reference genome, or EBV?
    microbial_unmapped_df = df_microbial[df_microbial["unmapped"] == True]
    summary[f"num_microbial_unmapped_{classifier}"] = microbial_unmapped_df.shape[0]
    df_microbial = df_microbial[df_microbial["unmapped"] == False]

    microbial_ebv_df = df_microbial[df_microbial["ref"].isin(ebv_accs)]
    summary[f"num_microbial_map_ebv_{classifier}"] = microbial_ebv_df.shape[0]

    microbial_host_df = df_microbial[is_human_ref(df_microbial["ref"])]
    summary[f"num_microbial_map_host_{classifier}"] = microbial_host_df.shape[0]

    # reads whose BLAST search could not be completed: not shown to be human, but not shown to be non-human either.
    # (BLAST confirmation of a human hit is leak tier 3, with its coverage and identity thresholds.)
    blast_failed = as_bool(microbial_host_df["blast_failed"]) if "blast_failed" in microbial_host_df else pd.Series(False, index=microbial_host_df.index)
    summary[f"num_microbial_map_host_blast_failed_{classifier}"] = int(blast_failed.sum())

    # of the reads the method kept; undefined when it kept none
    for name in ["unmapped", "map_ebv", "map_host"]:
        summary[f"prop_microbial_{name}_{classifier}"] = \
            summary[f"num_microbial_{name}_{classifier}"] / microbial_total if microbial_total else None

    data_file = Path(f"{prefix}_microbial_data.csv")
    microbial_host_df.to_csv(data_file, index=False)
    return microbial_host_df

def check_human_accs(microbial_host_df, classifier, prefix):
    #8. For reads which classify as microbial and map to host and have a blast human result, what human accessions
    human_accs = set()
    microbial_host_verified_accs = microbial_host_df[microbial_host_df["blast_human"]==True]["human_accs"]
    for i in microbial_host_verified_accs.dropna():
        human_accs.update(str(i).split(";"))

    if len(human_accs) > 0:
        accs_file = Path(f"{prefix}_human_accs.csv")
        with open(accs_file, "w") as f:
            f.write(",".join(human_accs))
        sys.stderr.write(f"Found human accessions which are classified as microbial for classifier {classifier}:\n{human_accs}\n")

def add_unclassified_to_summary(df, summary):
    #8. Collect basic stats for unclassified reads
    df_unclassified = df[df["status"] == "U"]
    unclassified_total = df_unclassified.shape[0]

    for column in ["length","mean_quality","confidence",'microbial_num_hits', 'microbial_prop','microbial_unique_prop', 'human_num_hits', 'human_prop', 'human_unique_prop']:
        summary[f"mean_{column}_unclassified"] = df_unclassified[column].mean()
        summary[f"median_{column}_unclassified"] = df_unclassified[column].median()
        summary[f"max_{column}_unclassified"] = df_unclassified[column].max()
        summary[f"min_{column}_unclassified"] = df_unclassified[column].min()

def add_leak_tiers(df, min_blast_cov, min_blast_pident, bitscore_ratio, min_aligned_prop=0.5, min_mapq=10):
    """Assign each read a leak tier (0 = not called microbial); each tier is a subset of the one above.
    1: called microbial
    2: 1 and maps to a human contig of the reference (--ref_bed), i.e. not unmapped, EBV, fungi or another contaminant, with the alignment
       covering at least min_aligned_prop of the read and MAPQ at least min_mapq (a short or ambiguous hit to T2T
       from a microbial read is not a leak)
    3: 2 and a BLAST human hit with at least min_blast_cov % query coverage and min_blast_pident % identity
    4: 3 and the best human bitscore is at least bitscore_ratio times the best non-human bitscore
       (or there was no non-human hit), so the read is human-specific rather than a shared region.
       Only assigned to reads searched with the non-human BLAST search (blast_nonhuman_run: --blast_nonhuman and
       blast_searched), as without it a read with no non-human hit cannot be told from one never compared."""
    for column in BLAST_COLUMNS[1:]:
        if column not in df.columns:
            df[column] = np.nan
    microbial = df["classification"] == "microbial"
    t2 = microbial & ~df["unmapped"] & is_human_ref(df["ref"])
    t2 = t2 & (pd.to_numeric(df["total_aligned_prop"], errors="coerce") >= min_aligned_prop) \
            & (pd.to_numeric(df["mapq"], errors="coerce") >= min_mapq)
    human_hit = good_human_hit(df, min_blast_cov, min_blast_pident)
    t3 = t2 & human_hit
    t4 = t3 & human_specific(df, bitscore_ratio)
    df["leak_tier"] = microbial.astype(int) + t2.astype(int) + t3.astype(int) + t4.astype(int)
    # Tier 1a, beside the chain: a kept read which maps nowhere in the reference (searched with --blast_unmapped) and
    # has a human BLAST hit passing the tier 3 thresholds (1); 2 if it is also human-specific by the tier 4 test
    t1a = microbial & df["unmapped"] & human_hit
    df["leak_tier1a"] = t1a.astype(int) + (t1a & human_specific(df, bitscore_ratio)).astype(int)
    return df

def good_human_hit(df, min_blast_cov, min_blast_pident):
    """A BLAST human hit with at least min_blast_cov % query coverage and min_blast_pident % identity."""
    human_hit = as_bool(df["blast_human"])
    if df["human_qcov"].notna().any():
        human_hit = human_hit & (df["human_qcov"] >= min_blast_cov) & (df["human_pident"] >= min_blast_pident)
    return human_hit

def human_specific(df, bitscore_ratio):
    """Searched with the non-human search, and the best human bitscore is at least bitscore_ratio times the best
    non-human one (or there was no non-human hit)."""
    nonhuman_run = as_bool(df["blast_nonhuman_run"])
    return nonhuman_run & (df["nonhuman_bitscore"].isna()
                           | (df["human_bitscore"] >= bitscore_ratio * df["nonhuman_bitscore"]))

def load_read_quals(path):
    """read_id, length and mean quality of every input read (read_qualities.py), or None without a table."""
    if path is None or os.path.basename(path) == "NO_FILE":
        return None
    quals = pd.read_csv(path, sep="\t", dtype={"read_id": str})
    quals["read_id"] = quals["read_id"].str.replace(r"/[12]$", "", regex=True)
    return quals.drop_duplicates("read_id").rename(columns={"length": "read_length", "mean_q": "read_mean_q"})

def add_read_quals(df, quals):
    """Add each read's length and mean quality (read_length, read_mean_q), from the input reads."""
    if quals is None:
        return df
    df = df.drop(columns=["read_length", "read_mean_q"], errors="ignore")
    old_size = df.shape[0]
    df = df.merge(quals, how="left", on="read_id")
    assert df.shape[0] == old_size, "The number of rows changed when adding the read qualities."
    return df

def add_complexity(df, path):
    """Add read_compression (read_complexity.py) for the reads the method kept; empty for the others."""
    if path is None or os.path.basename(path) == "NO_FILE":
        return df
    complexity = pd.read_csv(path, sep="\t", dtype={"read_id": str})
    complexity["read_id"] = complexity["read_id"].str.replace(r"/[12]$", "", regex=True)
    complexity = complexity.drop_duplicates("read_id").rename(columns={"compression": "read_compression"})
    old_size = df.shape[0]
    df = df.drop(columns=["read_compression"], errors="ignore").merge(complexity, how="left", on="read_id")
    assert df.shape[0] == old_size, "The number of rows changed when adding the read complexity."
    return df

def passes_eval_filter(df, min_qual, min_length):
    return (df["read_mean_q"] >= min_qual) & (df["read_length"] >= min_length)

def add_counts_view(df, summary, classifier, num_reads, num_missing, suffix="", microbial_mapped=True,
                    nonhuman_searched=True, blast_unmapped=False):
    """Counts, proportions and leak rates of one view of the reads: all of them (suffix "") or those passing the
    evaluation filter (suffix "_pass"). Every proportion and rate of a view has the same denominator, num_reads: every
    input read in the view, whatever the method did with it, including those it filtered out before classifying
    (Charon's F reads) and any missing from its output (num_missing), which count as not leaked. Then
    num_reads = num_host + num_microbial + num_unclassified + num_filtered + num_missing. Column names are
    <name><suffix>_<classifier>. Tiers 2-4 are left empty without microbial mapping, and tier 4 without the non-human
    BLAST search (--blast_nonhuman false), as they were not assessed."""
    def col(name):
        return f"{name}{suffix}_{classifier}"

    status, classification = df["status"], df["classification"]
    counts = {
        "num_host": int(((status == "C") & (classification == "human")).sum()),
        "num_microbial": int(((status == "C") & (classification == "microbial")).sum()),
        "num_unclassified": int((status == "U").sum()),
        "num_filtered": int((status == "F").sum()),
        "num_missing": num_missing,
    }
    summary[col("num_reads")] = num_reads
    for name, n in counts.items():
        summary[col(name)] = n
    summary[col("num_not_filtered")] = counts["num_host"] + counts["num_microbial"] + counts["num_unclassified"]
    denominator = max(num_reads, 1)
    for name in ["host", "microbial", "unclassified", "filtered", "missing"]:
        summary[col(f"prop_{name}")] = counts[f"num_{name}"] / denominator

    # leak tiers; each tier is a subset of the one above. The microbial reads are the reads a method keeps.
    tier2 = df["leak_tier"] >= 2
    for tier in [1, 2, 3, 4]:
        if (tier > 1 and not microbial_mapped) or (tier == 4 and not nonhuman_searched):
            # tiers 2-4 need the microbial reads mapped (and BLASTed), and tier 4 the non-human search
            for name in ["num_leak_tier", "leaks_per_million_tier", "leaks_per_kept_tier"]:
                summary[col(f"{name}{tier}")] = None
            continue
        n = int((df["leak_tier"] >= tier).sum())
        summary[col(f"num_leak_tier{tier}")] = n
        summary[col(f"leaks_per_million_tier{tier}")] = n / denominator * 1e6
        summary[col(f"leaks_per_kept_tier{tier}")] = n / counts["num_microbial"] if counts["num_microbial"] else None

    # Tiers 3 and 4 need a BLAST result: a tier 2 read which was never searched (--blast_max_reads, --blast_skip_methods)
    # cannot reach them, so they are also given among the tier 2 reads which were searched
    if microbial_mapped:
        searched = tier2 & df["blast_searched"].astype(bool)
        n_tier2, n_searched = int(tier2.sum()), int(searched.sum())
        summary[col("num_tier2_blast_searched")] = n_searched
        summary[col("blast_complete")] = n_searched == n_tier2
        for tier in [3, 4]:
            assessed = n_searched and (tier == 3 or nonhuman_searched)
            summary[col(f"prop_searched_leak_tier{tier}")] = \
                int((df["leak_tier"] >= tier).sum()) / n_searched if assessed else None
    else:
        for name in ["num_tier2_blast_searched", "blast_complete", "prop_searched_leak_tier3", "prop_searched_leak_tier4"]:
            summary[col(name)] = None

    # Tier 1a (--blast_unmapped): kept reads which map nowhere in the reference, with a human BLAST hit; _specific if
    # they also pass the tier 4 test. Left empty without that search.
    kept = (status == "C") & (classification == "microbial")
    unmapped = df["unmapped"].astype(bool) if "unmapped" in df.columns else pd.Series(False, index=df.index)
    tier1a = df["leak_tier1a"] if "leak_tier1a" in df.columns else pd.Series(0, index=df.index)
    kept_unmapped = kept & unmapped
    names_1a = ["num_kept_unmapped", "num_kept_unmapped_blast_searched", "blast_unmapped_complete"] + \
        [f"{name}tier1a{specific}" for specific in ("", "_specific")
         for name in ("num_leak_", "leaks_per_million_", "prop_searched_leak_")]
    if blast_unmapped and microbial_mapped:
        n_unmapped = int(kept_unmapped.sum())
        n_searched = int((kept_unmapped & df["blast_searched"].astype(bool)).sum())
        summary[col("num_kept_unmapped")] = n_unmapped
        summary[col("num_kept_unmapped_blast_searched")] = n_searched
        summary[col("blast_unmapped_complete")] = n_searched == n_unmapped
        for specific, level in (("", 1), ("_specific", 2)):
            if specific and not nonhuman_searched:
                for name in ("num_leak_", "leaks_per_million_", "prop_searched_leak_"):
                    summary[col(f"{name}tier1a{specific}")] = None
                continue
            n = int((tier1a >= level).sum())
            summary[col(f"num_leak_tier1a{specific}")] = n
            summary[col(f"leaks_per_million_tier1a{specific}")] = n / denominator * 1e6
            summary[col(f"prop_searched_leak_tier1a{specific}")] = n / n_searched if n_searched else None
    else:
        for name in names_1a:
            summary[col(name)] = None

    # sequence complexity (gzip compression ratio) of the reads kept, and of the leaks (--kept_complexity)
    compression = df["read_compression"] if "read_compression" in df.columns else None
    for name, selected in (("kept", kept), ("tier2", df["leak_tier"] >= 2), ("tier4", df["leak_tier"] >= 4),
                           ("tier1a", tier1a >= 1)):
        summary[col(f"median_compression_{name}")] = \
            compression[selected].median() if compression is not None and selected.any() else None


def generate_summary(df, prefix, classifier, quals, min_qual, min_length, host_mapped=True, microbial_mapped=True,
                     nonhuman_searched=True, blast_unmapped=False):
    """The summary row: counts and leak rates on all reads and on the reads passing the evaluation filter (_pass),
    then the host and microbial mapping results."""
    sys.stderr.write("GENERATE SUMMARY\n")
    summary = {}

    # The input reads (read_qualities.py) are the denominator, the same for every method; reads absent from a method's
    # output count as missing. Without the table, the reads in the method's output are all there is to go on.
    reported = set(df["read_id"])
    if quals is not None:
        num_reads, num_missing = quals.shape[0], int((~quals["read_id"].isin(reported)).sum())
    else:
        num_reads, num_missing = df.shape[0], 0
    add_counts_view(df, summary, classifier, num_reads, num_missing, microbial_mapped=microbial_mapped,
                    nonhuman_searched=nonhuman_searched, blast_unmapped=blast_unmapped)
    if num_missing:
        sys.stderr.write(f"WARNING: {num_missing} input reads are missing from the output of {classifier}\n")
    if microbial_mapped and not summary[f"blast_complete_{classifier}"]:
        sys.stderr.write(f"WARNING: {summary[f'num_tier2_blast_searched_{classifier}']} of "
                         f"{summary[f'num_leak_tier2_{classifier}']} tier 2 reads of {classifier} were BLAST searched, so "
                         f"its tier 3 and 4 counts are a lower bound; prop_searched_leak_tier3/4 are among the searched\n")
    if blast_unmapped and microbial_mapped and not summary[f"blast_unmapped_complete_{classifier}"]:
        sys.stderr.write(f"WARNING: {summary[f'num_kept_unmapped_blast_searched_{classifier}']} of "
                         f"{summary[f'num_kept_unmapped_{classifier}']} unmapped kept reads of {classifier} were BLAST "
                         f"searched, so its tier 1a counts are a lower bound\n")

    summary["eval_min_qual"] = min_qual
    summary["eval_min_length"] = min_length
    if quals is None:
        # no read qualities: the _pass view is not available, but its columns are written (empty) all the same
        for key in [k for k in summary if k.endswith(f"_{classifier}")]:
            summary[key[:-len(f"_{classifier}")] + f"_pass_{classifier}"] = None
    else:
        passing = df[passes_eval_filter(df, min_qual, min_length)]
        passing_quals = quals[passes_eval_filter(quals, min_qual, min_length)]
        add_counts_view(passing, summary, classifier, passing_quals.shape[0],
                        int((~passing_quals["read_id"].isin(reported)).sum()),
                        suffix="_pass", microbial_mapped=microbial_mapped, nonhuman_searched=nonhuman_searched,
                        blast_unmapped=blast_unmapped)

    add_host_counts_to_summary(df, summary, classifier, prefix, host_mapped)

    microbial_host_df = add_microbial_counts_to_summary(df, summary, classifier, prefix, microbial_mapped)
    check_human_accs(microbial_host_df, classifier, prefix)

    if classifier == "charon":
        add_unclassified_to_summary(df, summary)

    return summary

def write_table(df, path_without_ext):
    """Write parquet if pyarrow is installed, else gzipped CSV."""
    try:
        import pyarrow  # noqa: F401
        df.to_parquet(f"{path_without_ext}.parquet", index=False)
    except ImportError:
        sys.stderr.write("pyarrow is not installed, so writing gzipped CSV instead of parquet\n")
        df.to_csv(f"{path_without_ext}.csv.gz", index=False)

def write_compact_tables(df, prefix):
    """Compact per-sample outputs for aggregating across a large run, instead of loading the full CSV.
    _calls: one row per read with the classification, so methods can be compared read by read.
    _leaks: every read called microbial, with all features, mapping, BLAST and tier columns."""
    columns = ["read_id", "sample_id", "classifier", "classification", "status"]
    calls = df[columns].astype(str)
    for column in ["read_length", "read_mean_q", "read_compression"]:
        if column in df.columns:
            calls[column] = df[column]
    write_table(calls, f"{prefix}_calls")
    write_table(df[df["classification"] == "microbial"], f"{prefix}_leaks")

# Main method
def main():
    # Parse arguments
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "-i",
        dest="input",
        required=True,
        help="TSV output from classifier",
    )
    parser.add_argument(
        "-p",
        dest="prefix",
        required=True,
        help="Prefix for output CSV files",
    )
    parser.add_argument(
        "--host_sam",
        dest="host_sam",
        required=True,
        help="SAM file of mapping results from host-extracted file",
    )
    parser.add_argument(
        "--blast_nonhuman",
        dest="blast_nonhuman",
        action="store_true",
        help="The BLAST search also ran with human excluded (the pipeline's --blast_nonhuman), so leak tier 4 can be assessed; without it tier 4 is left empty",
    )
    parser.add_argument(
        "--blast_unmapped",
        dest="blast_unmapped",
        action="store_true",
        help="The kept reads which map nowhere in the reference were BLAST searched too (the pipeline's --blast_unmapped), so leak tier 1a can be assessed; without it the tier 1a columns are left empty",
    )
    parser.add_argument(
        "--complexity",
        dest="complexity",
        default=None,
        help="read_id and compression (read_complexity.py) of the reads the method kept, added to the per-read tables as read_compression",
    )
    parser.add_argument(
        "--no_host_mapping",
        dest="no_host_mapping",
        action="store_true",
        help="Host reads were not mapped (the host SAM is a placeholder), so leave the host mapping columns of the summary empty",
    )
    parser.add_argument(
        "--no_microbial_mapping",
        dest="no_microbial_mapping",
        action="store_true",
        help="Microbial reads were not mapped or BLASTed (the microbial SAM and BLAST result are placeholders), so leave the microbial mapping columns and leak tiers 2-4 of the summary empty",
    )
    parser.add_argument(
        "--host_sampled_ids",
        dest="host_sampled_ids",
        required=False,
        help="File of read ids (one per line) of the host reads which were mapped. Host reads not listed were not sampled and are excluded from the host mapping proportions",
    )
    parser.add_argument(
        "--microbial_sam",
        dest="microbial_sam",
        required=True,
        help="SAM file of mapping results from microbial-extracted file",
    )
    parser.add_argument(
        "--blast_result",
        dest="blast_result",
        required=True,
        help="TAB separated result from blastn showing top blast hits for microbial reads which map to T2T reference",
    )

    parser.add_argument(
        "--classifier",
        dest="classifier",
        required=True,
        help="Name of the classifier which produced the input (charon, charon_host_only, deacon, deacon_sensitive, nohuman)",
    )
    parser.add_argument(
        "--sample_id",
        dest="sample_id",
        required=False,
        help="Sample identifier. Taken from the input file name if not given",
    )
    parser.add_argument(
        "--ref_bed",
        dest="ref_bed",
        required=True,
        help="BED file of the human contigs of the mapping reference (name in column 4); reads mapped to any other contig are not human",
    )
    parser.add_argument("--min_blast_cov", dest="min_blast_cov", type=float, default=80, help="Minimum query coverage (%%) of a BLAST human hit to count at leak tier 3")
    parser.add_argument("--min_blast_pident", dest="min_blast_pident", type=float, default=90, help="Minimum identity (%%) of a BLAST human hit to count at leak tier 3")
    parser.add_argument("--min_aligned_prop", dest="min_aligned_prop", type=float, default=0.5, help="Minimum fraction of a read covered by its human alignment (primary plus supplementary) to count at leak tier 2")
    parser.add_argument("--min_mapq", dest="min_mapq", type=int, default=10, help="Minimum MAPQ of the human alignment to count at leak tier 2")
    parser.add_argument("--bitscore_ratio", dest="bitscore_ratio", type=float, default=1.1, help="Human bitscore must be at least this multiple of the best non-human bitscore to count at leak tier 4")
    parser.add_argument("--read_quals", dest="read_quals", default=None, help="read_id, length and mean_q of every input read (read_qualities.py), for the leak rates on reads passing --min_eval_qual and --min_eval_length")
    parser.add_argument("--min_eval_qual", dest="min_eval_qual", type=float, default=10, help="Mean quality a read needs for the leak rates on passing reads")
    parser.add_argument("--min_eval_length", dest="min_eval_length", type=int, default=0, help="Length a read needs for the leak rates on passing reads")

    args = parser.parse_args()
    human_contigs.update(load_ref_bed(args.ref_bed))
    sample_id = args.sample_id if args.sample_id else args.input.split("/")[-1].split(".")[0]

    # Start Program
    now = datetime.now()
    time = now.strftime("%m/%d/%Y, %H:%M:%S")
    sys.stderr.write("PROGRAM START TIME: " + time + "\n")

    mapped_df = load_both_sam(args.host_sam, args.microbial_sam)
    blast_df = collapse_mates(load_blast_info(args.blast_result), args.min_blast_cov, args.min_blast_pident,
                              args.bitscore_ratio)

    classifier, classifier_df = load_output(args.input, args.classifier)

    # The mapping and the BLAST results are each joined to the classifier's reads, not to each other: a read which
    # maps nowhere (searched with --blast_unmapped) has a BLAST result but no mapping
    sys.stderr.write("COMBINE CLASSIFIER, MAPPING AND BLAST DATA\n")
    old_size = classifier_df.shape[0]
    classifier_df = classifier_df.merge(mapped_df, how="left", on="read_id").merge(blast_df, how="left", on="read_id")
    assert classifier_df.shape[0] == old_size, "The number of rows in the classifier dataframe changed when combined with the mapping and BLAST data."

    classifier_df['ref_name'] = classifier_df['ref_name'].fillna("")
    classifier_df["unmapped"] = classifier_df["mapped_length"].isna()
    sampled_ids = load_sampled_ids(args.host_sampled_ids)
    classifier_df["host_sampled"] = True if sampled_ids is None else classifier_df["read_id"].isin(sampled_ids)
    if args.no_host_mapping:
        classifier_df["host_sampled"] = False
    # without microbial mapping, leak_tier is 1 for every microbial read because tiers 2-4 were not assessed
    classifier_df["microbial_mapped"] = not args.no_microbial_mapping
    for column in ["taxids", "names", "human_accs"]:
        classifier_df[column] = classifier_df[column].fillna("")
    for column in ["blast_human", "blast_failed", "blast_searched"]:
        classifier_df[column] = as_bool(classifier_df[column])
    # a read was compared with non-human sequence if it was searched in a run with the non-human search
    classifier_df["blast_nonhuman_run"] = classifier_df["blast_searched"] & args.blast_nonhuman

    classifier_df["sample_id"] = sample_id
    classifier_df["classifier"] = classifier
    classifier_df = add_leak_tiers(classifier_df, args.min_blast_cov, args.min_blast_pident, args.bitscore_ratio,
                                   args.min_aligned_prop, args.min_mapq)
    classifier_df.to_csv(Path(args.prefix + "_full.csv"), index=False)

    quals = load_read_quals(args.read_quals)
    classifier_df = add_read_quals(classifier_df, quals)
    classifier_df = add_complexity(classifier_df, args.complexity)

    write_compact_tables(classifier_df, args.prefix)

    summary = {"sample_id": sample_id}
    summary.update(generate_summary(classifier_df, args.prefix, classifier, quals, args.min_eval_qual,
                                    args.min_eval_length, host_mapped=not args.no_host_mapping,
                                    microbial_mapped=not args.no_microbial_mapping,
                                    nonhuman_searched=args.blast_nonhuman, blast_unmapped=args.blast_unmapped))
    with open(Path(args.prefix + "_summary.csv"), "w", newline="") as out_handle:
        writer = csv.DictWriter(out_handle, fieldnames=list(summary))
        writer.writeheader()
        writer.writerow(summary)

    now = datetime.now()
    time = now.strftime("%m/%d/%Y, %H:%M:%S")
    sys.stderr.write("PROGRAM END TIME: " + time + "\n")

    sys.exit(0)


if __name__ == "__main__":
    main()

