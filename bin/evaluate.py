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
import gzip
import math
import re
from collections import defaultdict

ebv_accs = ["NC_007605.1","NC_009334.1"]
mycoplasma_accs = ["NC_010163.1","NC_014921.1","NZ_CP009652.1","NZ_AP014657.1","NZ_LS991950.1","NZ_LR214940.1","NZ_LR214941.1","NZ_LR214942.1","NZ_LR214943.1","NZ_LR214944.1"]
other_accs = ["KC670213.1","XR_003525368.1","XR_003525370.1","KC670203.1"]
key = {
    "NC_060925.1": "Chromosome 1",
    "NC_060926.1": "Chromosome 2",
    "NC_060927.1": "Chromosome 3",
    "NC_060928.1": "Chromosome 4",
    "NC_060929.1": "Chromosome 5",
    "NC_060930.1": "Chromosome 6",
    "NC_060931.1": "Chromosome 7",
    "NC_060932.1": "Chromosome 8",
    "NC_060933.1": "Chromosome 9",
    "NC_060934.1": "Chromosome 10",
    "NC_060935.1": "Chromosome 11",
    "NC_060936.1": "Chromosome 12",
    "NC_060937.1": "Chromosome 13",
    "NC_060938.1": "Chromosome 14",
    "NC_060939.1": "Chromosome 15",
    "NC_060940.1": "Chromosome 16",
    "NC_060941.1": "Chromosome 17",
    "NC_060942.1": "Chromosome 18",
    "NC_060943.1": "Chromosome 19",
    "NC_060944.1": "Chromosome 20",
    "NC_060945.1": "Chromosome 21",
    "NC_060946.1": "Chromosome 22",
    "NC_060947.1": "Chromosome X",
    "NC_060948.1": "Chromosome Y",
    "JAGYVL020000058.1": "Mitochondrion"
}

def get_gc_ratio(inputStr):
    if len(inputStr) == 0:
        return 0
    seq = inputStr.upper()
    return (seq.count("G") + seq.count("C"))/len(seq)

def get_kmer_ratio(inputStr, k):
    kmers = set()
    max_size = math.pow(4,k)
    if len(inputStr) < k:
        return 0
    for i in range(len(inputStr) - k + 1):
        kmers.add(inputStr[i:i+k])
        if i%max_size == 0:
            if len(kmers) == max_size:
                break
    return len(kmers)/max_size

def get_mean_quality(qual):
    """Mean Phred quality of a SAM QUAL string, averaged over error probabilities."""
    if qual is None or qual == "*" or len(qual) == 0:
        return np.nan
    phred = np.frombuffer(qual.encode(), dtype=np.uint8).astype(float) - 33
    return float(-10 * np.log10(np.mean(np.power(10, -phred / 10))))

def load_contaminant_accs(path):
    """Read extra contaminant accessions (whitespace or comma separated) which should not be counted as human."""
    accs = []
    if path is None:
        return accs
    with open(path) as f:
        for line in f:
            for acc in line.replace(",", " ").split():
                if not acc.startswith("#"):
                    accs.append(acc)
    return accs

MAP_COLUMNS = ["read_id","ref","ref_name","pos","ref_start","ref_end","mapped_length","mismatches","identity","divergence","seq_length","gc_ratio","5mer_ratio","sam_mean_quality","A","C","G","T","mapped_prop","mates_mapped",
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
        map_details = []
        # supplementary alignments (the other pieces of a read which maps in parts, e.g. a chimera) are not
        # reported as the read's mapping, but are counted: how many there are and how much of the read they cover
        supplementary = defaultdict(lambda: [0, 0])
        in_file = open(sam, 'r')
        in_sam = Reader(in_file)
        for x in in_sam:
            read_id, status, ref, pos, ref_coords, mapped_length = x.qname, x.flag, x.rname, x.pos, x.coords, len(x)
            # skip unmapped (0x4), secondary (0x100) and supplementary (0x800) alignments. For single-end reads
            # that leaves flags 0 and 16, as before; for pairs it keeps the primary alignment of each mate.
            if status & 0x800 and not status & 0x104:
                supp_aligned = cigar_summary(x.cigar)[2]
                supplementary[read_id][0] += 1
                supplementary[read_id][1] += supp_aligned
                continue
            if status & 0x904:
                continue
            mismatches, divergence =  x.tags["NM"], x.tags["de"]
            ref_name = None
            if ref in ebv_accs:
                ref_name = "EBV"
            elif ref in mycoplasma_accs:
                ref_name = "mycoplasma"
            elif ref in other_accs:
                ref_name = "other"
            elif ref in key:
                ref_name = key[ref]
            entry={"read_id": read_id, "ref": ref, "ref_name":ref_name, "pos":pos, "ref_start":ref_coords[0], "ref_end":ref_coords[-1], "mapped_length":int(mapped_length), "mismatches": int(mismatches), "identity": 1-(float(mismatches)/float(mapped_length)), "divergence":float(divergence)}
            entry["seq_length"] = len(x.seq)
            entry["gc_ratio"] = get_gc_ratio(x.seq)
            entry["5mer_ratio"] = get_kmer_ratio(x.seq, 5)
            entry["sam_mean_quality"] = get_mean_quality(x.qual)
            for motif in ["A","C","G","T"]:
                entry[motif] = x.gapped('seq').count(motif)
            entry["mapped_prop"] = entry["mapped_length"] / entry["seq_length"]
            entry["mates_mapped"] = 1
            clip_left, clip_right, aligned = cigar_summary(x.cigar)
            entry["mapq"] = int(x.mapq)
            entry["strand"] = "-" if status & 0x10 else "+"
            # where the aligned part sits in the read, counted from the start of the read as sequenced (the CIGAR of a
            # reverse strand alignment runs the other way)
            entry["query_start"] = clip_right if status & 0x10 else clip_left
            entry["query_end"] = entry["query_start"] + aligned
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
        for read_id, entry in best.items():
            n_supp, supp_aligned = supplementary.get(read_id, (0, 0))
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
                 "nonhuman_pident", "nonhuman_taxid", "nonhuman_name", "blast_nonhuman_run", "blast_failed"]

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
    nonhuman_run = False
    failed_ids = set()
    with open(blast_results, 'r') as f:
        for line in f:
            if len(line.strip())==0:
                continue
            if line.startswith("failed\t"):
                # the read could not be searched (e.g. a remote BLAST kept failing), so it has no BLAST result
                failed_ids.add(line.rstrip("\n").split("\t")[1])
                continue
            hit_set, parts = parse_blast_line(line)
            qseqid,sacc,sscinames,staxids,sstart,send,evalue,pident,length,bitscore,qcovs = parts
            pident, bitscore, qcovs = float(pident), float(bitscore), float(qcovs)
            if hit_set == "nonhuman":
                nonhuman_run = True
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
    for read_id in failed_ids - set(details):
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
        entry["taxids"] = ";".join(sorted(set(entry["taxids"])))
        entry["names"] = ";".join(sorted(set(entry["names"])))
        entry["human_accs"] = ";".join(sorted(set(entry["human_accs"])))
        entry["blast_nonhuman_run"] = nonhuman_run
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
    human = df["blast_human"].fillna(False).astype(bool)
    good = human & (df["human_qcov"] >= min_blast_cov) & (df["human_pident"] >= min_blast_pident)
    specific = good & (df["nonhuman_bitscore"].isna() | (df["human_bitscore"] >= bitscore_ratio * df["nonhuman_bitscore"]))
    df["_searched"] = ~df["blast_failed"].fillna(False).astype(bool)
    df["_specific"], df["_good"], df["_human"] = specific, good, human
    df["_bitscore"] = df["human_bitscore"].fillna(-1)
    all_failed = ~df.groupby("pair_id")["_searched"].transform("any")
    df["blast_failed"] = all_failed
    df = df.sort_values(["_searched", "_specific", "_good", "_human", "_bitscore"], ascending=False, kind="stable")
    df = df.drop_duplicates("pair_id", keep="first")
    df["read_id"] = df["pair_id"]
    return df[blast_df.columns].reset_index(drop=True)


def load_both_sam(host_sam, microbial_sam):
    host_df = load_map_info_from_sam(host_sam)
    #host_df["sam"] = "host"
    microbial_df = load_map_info_from_sam(microbial_sam)
    host_df.drop(host_df[host_df.read_id.isin(microbial_df.read_id)].index, inplace=True)
    #microbial_df["sam"] = "microbial"
    sys.stderr.write("COMBINE DATAFRAMES\n")
    df = pd.concat([host_df, microbial_df], ignore_index=True)
    return df

def load_sampled_ids(path):
    """Read ids of the host reads which were mapped, one per line. None means no sampling information
    (no file, or an empty one), in which case all host reads are treated as sampled."""
    if path is None:
        return None
    with open(path) as f:
        ids = {line.strip() for line in f if line.strip()}
    sys.stderr.write("Host reads sampled for mapping: " + str(len(ids)) + "\n")
    return ids if ids else None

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
    if classifier.endswith("_host_only"):
        called_not_host = (df["status"] == "C") & df["classification"].notna() & (df["classification"] != "human")
        if called_not_host.any():
            # Charon v1.1.9 and later call a read non_host only when the evidence supports it (and extract only those);
            # the rest are unclassified (U), as for the full index. Count the non_host calls as microbial.
            df.loc[called_not_host, "classification"] = "microbial"
        else:
            # Charon up to v1.1.8 called only host with a host-only index: every other read is U and is kept, so
            # treat it as microbial classified, as for the other host depletion tools.
            df.loc[classified, "status"] = "C"
            df.loc[classified, "classification"] = np.where(df.loc[classified, "classification"] == "human", "human", "microbial")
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
    

def add_classified_counts_to_summary(df, summary, classifier):
    #1. How many host, microbial, unclassified reads were there for charon?
    g = df.groupby(["status","classification"]).count()

    if ("C","human") in g["read_id"].index:
        summary[f"num_host_{classifier}"] = g["read_id"]["C"]["human"]
    else:
        summary[f"num_host_{classifier}"] = 0

    if ("C","microbial") in g["read_id"].index:
        summary[f"num_microbial_{classifier}"] = g["read_id"]["C"]["microbial"]
    else:
        summary[f"num_microbial_{classifier}"] = 0

    if ("U","") in g["read_id"].index:
        summary[f"num_unclassified_{classifier}"] = g["read_id"]["U"][""]
    else:
        summary[f"num_unclassified_{classifier}"] = 0

    # reads removed before classification: reported, but not part of the total the proportions are taken over
    summary[f"num_filtered_{classifier}"] = int((df["status"] == "F").sum())

    summary["total"] = summary[f"num_host_{classifier}"] + summary[f"num_microbial_{classifier}"] + summary[f"num_unclassified_{classifier}"]
    summary["total_with_filtered"] = summary["total"] + summary[f"num_filtered_{classifier}"]
    summary[f"classified_{classifier}"] = summary[f"num_host_{classifier}"] + summary[f"num_microbial_{classifier}"]

    #2. Scale these to proportions
    total = max(summary["total"], 1)
    summary[f"prop_host_{classifier}"] = summary[f"num_host_{classifier}"]/total
    summary[f"prop_microbial_{classifier}"] = summary[f"num_microbial_{classifier}"]/total
    summary[f"prop_unclassified_{classifier}"] = summary[f"num_unclassified_{classifier}"]/total

    return summary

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

    host_host_df = df_host[~df_host["ref"].isin(ebv_accs + mycoplasma_accs + other_accs)]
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
        for name in ["unmapped", "map_ebv", "map_host", "map_host_verified"]:
            summary[f"num_microbial_{name}_{classifier}"] = None
            summary[f"prop_microbial_{name}_{classifier}"] = None
        empty = df_microbial.iloc[0:0]
        empty.to_csv(Path(f"{prefix}_microbial_data.csv"), index=False)
        return empty

    #6. Of the microbial reads, what proportion map back to the host reference genome, or EBV?
    microbial_unmapped_df = df_microbial[df_microbial["unmapped"] == True]
    summary[f"num_microbial_unmapped_{classifier}"] = microbial_unmapped_df.shape[0]
    df_microbial = df_microbial[df_microbial["unmapped"] == False]

    microbial_ebv_df = df_microbial[df_microbial["ref"].isin(ebv_accs)]
    summary[f"num_microbial_map_ebv_{classifier}"] = microbial_ebv_df.shape[0]

    microbial_host_df = df_microbial[~df_microbial["ref"].isin(ebv_accs + mycoplasma_accs + other_accs)]
    summary[f"num_microbial_map_host_{classifier}"] = microbial_host_df.shape[0]

    microbial_host_verified_df = microbial_host_df[microbial_host_df["blast_human"]==True]
    summary[f"num_microbial_map_host_verified_{classifier}"] = microbial_host_verified_df.shape[0]
    # reads whose BLAST search could not be completed: they are not verified, but not shown to be non-human either
    blast_failed = microbial_host_df["blast_failed"].fillna(False).astype(bool) if "blast_failed" in microbial_host_df else pd.Series(False, index=microbial_host_df.index)
    summary[f"num_microbial_map_host_blast_failed_{classifier}"] = int(blast_failed.sum())

    if microbial_total > 0:
        summary[f"prop_microbial_unmapped_{classifier}"] = summary[f"num_microbial_unmapped_{classifier}"]/microbial_total
        summary[f"prop_microbial_map_ebv_{classifier}"] = summary[f"num_microbial_map_ebv_{classifier}"]/microbial_total
        summary[f"prop_microbial_map_host_{classifier}"] = summary[f"num_microbial_map_host_{classifier}"]/microbial_total
        summary[f"prop_microbial_map_host_verified_{classifier}"] = summary[f"num_microbial_map_host_verified_{classifier}"]/microbial_total
    else:
        summary[f"prop_microbial_unmapped_{classifier}"] = 0
        summary[f"prop_microbial_map_ebv_{classifier}"] = 0
        summary[f"prop_microbial_map_host_{classifier}"] = 0
        summary[f"prop_microbial_map_host_verified_{classifier}"] = 0

    data_file = Path(f"{prefix}_microbial_data.csv")
    microbial_host_df.to_csv(data_file, index=False)
    return microbial_host_df

def check_related_taxa(microbial_host_df, classifier, prefix):
    #7. For reads which classify as microbial and minimap to host but do not have a blast human result, what taxa does blast return
    related_taxa = set()
    microbial_host_unverified_ids = microbial_host_df[microbial_host_df["blast_human"]==False]["taxids"]
    for i in microbial_host_unverified_ids.dropna():
        related_taxa.update([t for t in str(i).split(";") if t.isdigit() and t != "0"])

    if len(related_taxa) > 0:
        import taxoniq
        taxa_file = Path(f"{prefix}_related_taxa.csv")
        with open(taxa_file, "w") as f:
            species_ids = []
            species_names = []
            for taxid in sorted(related_taxa):
                try:
                    t = taxoniq.Taxon(int(taxid))
                    lineage = t.ranked_lineage
                except KeyError:
                    sys.stderr.write(f"Taxon {taxid} not found in taxoniq\n")
                    continue
                for s in lineage:
                    if s.rank.name == "species":
                        if s.tax_id not in species_ids:
                            species_ids.append(s.tax_id)
                            species_names.append(s.scientific_name)
            species_ids = [str(id) for id in species_ids]
            f.write(f"{','.join(sorted(related_taxa))}\n")
            f.write(f"{','.join(species_ids)}\n")
            f.write(f"{','.join(species_names)}\n")
        sys.stderr.write(f"Found microbial taxa which are closely related to human for classifier {classifier}:\n{species_names}\n")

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
    2: 1 and maps to the human (T2T) reference, i.e. not unmapped, EBV or another contaminant, with the alignment
       covering at least min_aligned_prop of the read and MAPQ at least min_mapq (a short or ambiguous hit to T2T
       from a microbial read is not a leak)
    3: 2 and a BLAST human hit with at least min_blast_cov % query coverage and min_blast_pident % identity
    4: 3 and the best human bitscore is at least bitscore_ratio times the best non-human bitscore
       (or there was no non-human hit), so the read is human-specific rather than a shared region.
       Only assigned when the non-human BLAST search was run."""
    for column in BLAST_COLUMNS[1:]:
        if column not in df.columns:
            df[column] = np.nan
    microbial = df["classification"] == "microbial"
    t2 = microbial & ~df["unmapped"] & ~df["ref"].isin(ebv_accs + mycoplasma_accs + other_accs)
    t2 = t2 & (pd.to_numeric(df["total_aligned_prop"], errors="coerce") >= min_aligned_prop) \
            & (pd.to_numeric(df["mapq"], errors="coerce") >= min_mapq)
    human_hit = df["blast_human"].fillna(False).astype(bool)
    if df["human_qcov"].notna().any():
        human_hit = human_hit & (df["human_qcov"] >= min_blast_cov) & (df["human_pident"] >= min_blast_pident)
    t3 = t2 & human_hit
    nonhuman_run = df["blast_nonhuman_run"].fillna(False).astype(bool)
    better_than_nonhuman = df["nonhuman_bitscore"].isna() | (df["human_bitscore"] >= bitscore_ratio * df["nonhuman_bitscore"])
    t4 = t3 & nonhuman_run & better_than_nonhuman
    df["leak_tier"] = microbial.astype(int) + t2.astype(int) + t3.astype(int) + t4.astype(int)
    return df

def add_leak_tiers_to_summary(df, summary, classifier, microbial_mapped=True):
    total = max(df.shape[0], 1)
    for tier in [1, 2, 3, 4]:
        if tier > 1 and not microbial_mapped:
            # tiers 2-4 need the microbial reads mapped (and BLASTed), so they were not assessed
            summary[f"num_leak_tier{tier}_{classifier}"] = None
            summary[f"leaks_per_million_tier{tier}_{classifier}"] = None
            continue
        n = int((df["leak_tier"] >= tier).sum())
        summary[f"num_leak_tier{tier}_{classifier}"] = n
        summary[f"leaks_per_million_tier{tier}_{classifier}"] = n / total * 1e6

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

def passes_eval_filter(df, min_qual, min_length):
    return (df["read_mean_q"] >= min_qual) & (df["read_length"] >= min_length)

def add_pass_leak_tiers_to_summary(df, summary, classifier, quals, min_qual, min_length, microbial_mapped=True):
    """Leaks among the reads with mean quality >= min_qual and length >= min_length. The denominator is every input
    read passing the filter, the same for every method, whether or not the method classified it (Charon's filtered
    reads count as not leaked). The rates on all reads (add_leak_tiers_to_summary) mix the reads a method filters out
    with those it classifies well; these compare the methods on the same reads."""
    summary["eval_min_qual"] = min_qual
    summary["eval_min_length"] = min_length
    if quals is None:
        summary[f"num_reads_pass_{classifier}"] = None
        for tier in [1, 2, 3, 4]:
            summary[f"num_leak_tier{tier}_pass_{classifier}"] = None
            summary[f"leaks_per_million_tier{tier}_pass_{classifier}"] = None
        return
    total = int(passes_eval_filter(quals, min_qual, min_length).sum())
    summary[f"num_reads_pass_{classifier}"] = total
    passing = df[passes_eval_filter(df, min_qual, min_length)]
    for tier in [1, 2, 3, 4]:
        if tier > 1 and not microbial_mapped:
            summary[f"num_leak_tier{tier}_pass_{classifier}"] = None
            summary[f"leaks_per_million_tier{tier}_pass_{classifier}"] = None
            continue
        n = int((passing["leak_tier"] >= tier).sum())
        summary[f"num_leak_tier{tier}_pass_{classifier}"] = n
        summary[f"leaks_per_million_tier{tier}_pass_{classifier}"] = n / max(total, 1) * 1e6

def generate_summary(df, prefix, classifier, host_mapped=True, microbial_mapped=True):
    sys.stderr.write("GENERATE SUMMARY\n")
    summary = {}

    add_classified_counts_to_summary(df, summary, classifier)

    add_host_counts_to_summary(df, summary, classifier, prefix, host_mapped)

    microbial_host_df = add_microbial_counts_to_summary(df, summary, classifier, prefix, microbial_mapped)
    check_related_taxa(microbial_host_df, classifier, prefix)
    check_human_accs(microbial_host_df, classifier, prefix)

    add_leak_tiers_to_summary(df, summary, classifier, microbial_mapped)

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
    for column in ["read_length", "read_mean_q"]:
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
        required=False,
        help="SAM file of mapping results from host-extracted file",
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
        required=False,
        help="SAM file of mapping results from microbial-extracted file",
    )
    parser.add_argument(
        "--blast_result",
        dest="blast_result",
        required=False,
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
        "--contaminant_accs",
        dest="contaminant_accs",
        required=False,
        help="File of extra reference accessions (whitespace or comma separated) which are real contaminants rather than human",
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
    other_accs.extend(load_contaminant_accs(args.contaminant_accs))
    sample_id = args.sample_id if args.sample_id else args.input.split("/")[-1].split(".")[0]

    # Start Program
    now = datetime.now()
    time = now.strftime("%m/%d/%Y, %H:%M:%S")
    sys.stderr.write("PROGRAM START TIME: " + time + "\n")

    full_file = Path(args.prefix + "_full.csv")
    if not full_file.is_file():
        if args.host_sam is None or args.microbial_sam is None or args.blast_result is None:
            sys.stderr.write("If the full CSV file does not exist, then --host_sam, --microbial_sam and --blast_result must be provided\n")
            sys.exit(1)
            
        mapped_df = load_both_sam(args.host_sam, args.microbial_sam)
        mapped_df.to_csv("mapped_df.csv")

        blast_df = collapse_mates(load_blast_info(args.blast_result), args.min_blast_cov, args.min_blast_pident,
                                  args.bitscore_ratio)
        blast_df.to_csv("blast_df.csv")

        combined_df = mapped_df.merge(blast_df, how="left", on="read_id")
        combined_df.to_csv("combined_df.csv")
        assert combined_df.shape[0] == mapped_df.shape[0], "The number of rows in the combined dataframe does not match the mapped dataframe."

        classifier, classifier_df = load_output(args.input, args.classifier)

        sys.stderr.write("COMBINE CLASSIFIER AND MAPPING DATA\n")
        old_size = classifier_df.shape[0]
        classifier_df = classifier_df.merge(combined_df, how="left", on="read_id")
        assert classifier_df.shape[0] == old_size, "The number of rows in the charon dataframe changed when combined with mapping dataframe."
        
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
        classifier_df["blast_human"] = classifier_df["blast_human"].fillna(False).astype(bool)
        classifier_df["blast_nonhuman_run"] = classifier_df["blast_nonhuman_run"].fillna(False).astype(bool)
        classifier_df["blast_failed"] = classifier_df["blast_failed"].fillna(False).astype(bool)

        classifier_df["sample_id"] = sample_id
        classifier_df["classifier"] = classifier
        classifier_df = add_leak_tiers(classifier_df, args.min_blast_cov, args.min_blast_pident, args.bitscore_ratio,
                                       args.min_aligned_prop, args.min_mapq)
        classifier_df.to_csv(full_file, index=False)
    else:
        classifier_df = pd.read_csv(full_file, index_col=None)
        classifier = args.classifier
        classifier_df['classification'] = classifier_df['classification'].fillna("")
        classifier_df = add_leak_tiers(classifier_df, args.min_blast_cov, args.min_blast_pident, args.bitscore_ratio,
                                       args.min_aligned_prop, args.min_mapq)

    quals = load_read_quals(args.read_quals)
    classifier_df = add_read_quals(classifier_df, quals)

    write_compact_tables(classifier_df, args.prefix)

    summary = generate_summary(classifier_df, args.prefix, classifier, host_mapped=not args.no_host_mapping,
                               microbial_mapped=not args.no_microbial_mapping)
    add_pass_leak_tiers_to_summary(classifier_df, summary, classifier, quals, args.min_eval_qual, args.min_eval_length,
                                   microbial_mapped=not args.no_microbial_mapping)

    # Save to CSV
    fieldnames = ["sample_id"] + list(summary.keys())
    summary["sample_id"] = sample_id

    summary_file = Path(args.prefix + "_summary.csv")
    writer = None
    if summary_file.is_file():
        out_handle = open(summary_file, 'a', newline='')
        writer = csv.DictWriter(out_handle, fieldnames=fieldnames)
    else:
        out_handle = open(summary_file, 'w', newline='')
        writer = csv.DictWriter(out_handle, fieldnames=fieldnames)
        writer.writeheader()
    writer.writerow(summary)

    now = datetime.now()
    time = now.strftime("%m/%d/%Y, %H:%M:%S")
    sys.stderr.write("PROGRAM END TIME: " + time + "\n")

    sys.exit(0)


if __name__ == "__main__":
    main()

