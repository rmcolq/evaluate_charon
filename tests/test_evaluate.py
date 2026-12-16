"""Tests of bin/evaluate.py. Standard library unittest; run from the repository root with

    python -m unittest discover -s tests

(pytest also runs them). Needs pandas, numpy and simplesam, as evaluate.py does.
"""
import csv
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")
sys.path.insert(0, BIN)
import evaluate  # noqa: E402

REF_BED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources", "T2T_ref.bed")
CHR1 = "NC_060925.1"
MITO = "JAGYVL020000058.1"
FUNGUS = "NC_001133.9"  # any contig of the reference which is not in the BED file
EBV = "NC_007605.1"


def write(path, text):
    with open(path, "w") as f:
        f.write(text)
    return path


class HumanContigs(unittest.TestCase):
    def setUp(self):
        evaluate.human_contigs.clear()
        evaluate.human_contigs.update(evaluate.load_ref_bed(REF_BED))

    def test_bed_names(self):
        self.assertEqual(evaluate.ref_name(CHR1), "chr1")
        self.assertEqual(evaluate.ref_name("NC_060947.1"), "chrX")
        self.assertEqual(evaluate.ref_name(MITO), "chrM")
        self.assertEqual(evaluate.ref_name(EBV), "EBV")
        self.assertEqual(evaluate.ref_name(FUNGUS), "non-human")

    def test_only_bed_contigs_are_human(self):
        refs = pd.Series([CHR1, MITO, FUNGUS, EBV, np.nan])
        self.assertEqual(evaluate.is_human_ref(refs).tolist(), [True, True, False, False, False])

    def test_fungal_read_is_not_tier2(self):
        df = pd.DataFrame({
            "read_id": ["human", "fungus", "ebv", "unmapped", "host_call"],
            "classification": ["microbial", "microbial", "microbial", "microbial", "human"],
            "unmapped": [False, False, False, True, False],
            "ref": [CHR1, FUNGUS, EBV, np.nan, CHR1],
            "total_aligned_prop": [0.9, 0.9, 0.9, np.nan, 0.9],
            "mapq": [60, 60, 60, np.nan, 60],
        })
        df = evaluate.add_leak_tiers(df, 50, 70, 1.1)
        self.assertEqual(df["leak_tier"].tolist(), [2, 1, 1, 1, 0])


class BlastSearched(unittest.TestCase):
    HIT = "\t".join(["{}", "acc1", "Homo sapiens", "9606", "1", "100", "1e-50", "99.0", "100", "180.0", "95"])

    def test_searched_reads_are_marked(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "blast.txt"),
                         "searched\tno_hits\n"
                         "searched\thuman\n" + "all\t" + self.HIT.format("human") + "\n"
                         "failed\tfailed_read\n")
            df = evaluate.load_blast_info(path).set_index("read_id")
        self.assertEqual(sorted(df.index), ["failed_read", "human", "no_hits"])
        self.assertTrue(df.loc["no_hits", "blast_searched"])
        self.assertFalse(df.loc["no_hits", "blast_human"])
        self.assertTrue(df.loc["human", "blast_searched"])
        self.assertTrue(df.loc["human", "blast_human"])
        self.assertFalse(df.loc["failed_read", "blast_searched"])
        self.assertTrue(df.loc["failed_read", "blast_failed"])

    def test_a_human_hit_below_90_after_another_taxon_counts(self):
        # no human database: the unfiltered search's first hit is a bacterium, then a human hit at 80% identity. The
        # taxon summary leaves the human hit out (below 90% after the first taxon), but it is still a human hit
        bacterium = "\t".join(["r", "acc2", "E. coli", "562", "1", "100", "1e-50", "95.0", "100", "190.0", "95"])
        human = "\t".join(["r", "acc1", "Homo sapiens", "9606", "1", "100", "1e-40", "80.0", "100", "150.0", "90"])
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "blast.txt"), f"searched\tr\nall\t{bacterium}\nall\t{human}\n")
            df = evaluate.load_blast_info(path).set_index("read_id")
        self.assertTrue(df.loc["r", "blast_human"])
        self.assertEqual(df.loc["r", "pident"], 80.0)
        self.assertEqual(df.loc["r", "taxids"], "562")
        self.assertTrue(evaluate.good_human_hit(df, 50, 70).loc["r"])

    def test_best_hit_coordinates_come_from_the_best_hit(self):
        # qseqid sacc sscinames staxids sstart send evalue pident length bitscore qcovs qstart qend; the better hit of
        # each side comes second, so every column must move with the bitscore
        def line(search, sacc, name, taxid, sstart, send, bitscore, qstart, qend):
            return "\t".join([search, "r", sacc, name, taxid, str(sstart), str(send), "1e-50", "97.0", "300",
                              str(bitscore), "90", str(qstart), str(qend)])
        lines = [line("human", "chrM_weak", "Homo sapiens", "9606", 10, 300, 400.0, 5, 295),
                 line("human", "chrM", "Homo sapiens", "9606", 1000, 1300, 500.0, 1, 301),
                 line("nonhuman", "MT_cow", "Bos taurus", "9913", 50, 350, 480.0, 2, 300),
                 line("nonhuman", "MT_frog", "Rana", "8400", 1601, 1900, 510.0, 3, 302),
                 line("nonhuman", "MT_fish", "Danio", "7955", 1, 300, 505.0, 4, 303)]
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "blast.txt"), "searched\tr\n" + "\n".join(lines) + "\n")
            df = evaluate.load_blast_info(path).set_index("read_id")
        r = df.loc["r"]
        self.assertEqual((r["human_bitscore"], r["human_acc"], r["human_hit"], r["human_qstart"], r["human_qend"]),
                         (500.0, "chrM", "chrM:1000-1300", 1, 301))
        self.assertEqual((r["nonhuman_bitscore"], r["nonhuman_acc"], r["nonhuman_hit"], r["nonhuman_qstart"],
                          r["nonhuman_qend"], r["nonhuman_name"]), (510.0, "MT_frog", "MT_frog:1601-1900", 3, 302, "Rana"))

    def test_line_without_read_coordinates_still_parses(self):
        # an 11-column line, from before qstart and qend were added (an older result or cache): coordinates empty
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "blast.txt"), "searched\told\nall\t" + self.HIT.format("old") + "\n")
            df = evaluate.load_blast_info(path).set_index("read_id")
        self.assertEqual((df.loc["old", "human_bitscore"], df.loc["old", "human_acc"]), (180.0, "acc1"))
        self.assertTrue(pd.isna(df.loc["old", "human_qstart"]) and pd.isna(df.loc["old", "human_qend"]))
        self.assertTrue(pd.isna(df.loc["old", "nonhuman_qstart"]))
        with self.assertRaises(ValueError):
            evaluate.parse_blast_line("all\tr\tacc1\tHomo sapiens\n")

    def test_a_pair_is_searched_if_either_mate_was(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "blast.txt"), "searched\tpair/1\nfailed\tpair/2\n")
            df = evaluate.collapse_mates(evaluate.load_blast_info(path), 50, 70, 1.1)
        self.assertEqual(df["read_id"].tolist(), ["pair"])
        self.assertTrue(df["blast_searched"].iloc[0])
        self.assertFalse(df["blast_failed"].iloc[0])


class CharonOutput(unittest.TestCase):
    def test_host_only_v119(self):
        rows = ["C\tr1\thuman\t1000\t50\t20\t30\t0.4\thuman:40:0.8:0.5:1 ",
                "C\tr2\tnon_host\t1000\t50\t20\t0\t0.4\thuman:0:0:0:0.0001 ",
                "U\tr3\t\t250\t12\t19\t5\t0.5\thuman:4:0.3:0.3:1 ",
                "F\tr4\t\t100\t0\t5\t0\tNA\tfilter:too_short"]
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "x.out"), "\n".join(rows) + "\n")
            df = evaluate.load_charon_output(path, "charon_host_only").set_index("read_id")
        self.assertEqual(df["charon_host_only"].tolist(), ["human", "microbial", "unclassified", "filtered"])
        self.assertEqual(df["status"].tolist(), ["C", "C", "U", "F"])


class CountViews(unittest.TestCase):
    def frame(self):
        # 10 reads: 3 host, 4 microbial (tiers 1, 2, 3, 4), 1 unclassified, 2 filtered
        return pd.DataFrame({
            "status": ["C"] * 7 + ["U", "F", "F"],
            "classification": ["human"] * 3 + ["microbial"] * 4 + [""] * 3,
            "leak_tier": [0, 0, 0, 1, 2, 3, 4, 0, 0, 0],
            "blast_searched": [False] * 4 + [False, True, True] + [False] * 3,
            "read_mean_q": [20, 20, 5, 20, 20, 20, 5, 20, 5, 20],
            "read_length": [1000] * 10,
        })

    def test_all_reads_view(self):
        summary = {}
        evaluate.add_counts_view(self.frame(), summary, "m", 10, 0)
        self.assertEqual(summary["num_reads_m"], 10)
        self.assertEqual([summary[f"num_{c}_m"] for c in ["host", "microbial", "unclassified", "filtered"]], [3, 4, 1, 2])
        self.assertEqual(summary["num_not_filtered_m"], 8)
        self.assertAlmostEqual(sum(summary[f"prop_{c}_m"] for c in ["host", "microbial", "unclassified", "filtered", "missing"]), 1)
        self.assertEqual([summary[f"num_leak_tier{t}_m"] for t in [1, 2, 3, 4]], [4, 3, 2, 1])
        self.assertEqual(summary["leaks_per_million_tier2_m"], 3 / 10 * 1e6)
        self.assertEqual(summary["leaks_per_kept_tier2_m"], 3 / 4)
        # the tier 2 read at tier 2 only was never searched
        self.assertEqual(summary["num_tier2_blast_searched_m"], 2)
        self.assertFalse(summary["blast_complete_m"])
        self.assertEqual(summary["prop_searched_leak_tier3_m"], 1.0)
        self.assertEqual(summary["prop_searched_leak_tier4_m"], 0.5)

    def test_pass_view_has_the_same_columns(self):
        df = self.frame()
        quals = df[["read_mean_q", "read_length"]]
        passing = df[evaluate.passes_eval_filter(df, 10, 0)]
        all_view, pass_view = {}, {}
        evaluate.add_counts_view(df, all_view, "m", 10, 0)
        evaluate.add_counts_view(passing, pass_view, "m", int(evaluate.passes_eval_filter(quals, 10, 0).sum()), 0,
                                 suffix="_pass")
        self.assertEqual({k.removesuffix("_m") for k in all_view}, {k.removesuffix("_pass_m") for k in pass_view})
        self.assertEqual(pass_view["num_reads_pass_m"], 7)
        self.assertEqual([pass_view[f"num_{c}_pass_m"] for c in ["host", "microbial", "unclassified", "filtered"]],
                         [2, 3, 1, 1])
        self.assertAlmostEqual(sum(pass_view[f"prop_{c}_pass_m"] for c in ["host", "microbial", "unclassified", "filtered"]), 1)

    def test_not_mapped_leaves_tiers_2_to_4_empty(self):
        summary = {}
        evaluate.add_counts_view(self.frame(), summary, "m", 10, 0, microbial_mapped=False)
        self.assertEqual(summary["num_leak_tier1_m"], 4)
        self.assertIsNone(summary["num_leak_tier2_m"])
        self.assertIsNone(summary["blast_complete_m"])

    def test_missing_reads_are_in_the_denominator(self):
        # 12 input reads, 2 of them not in the method's output
        summary = {}
        evaluate.add_counts_view(self.frame(), summary, "m", 12, 2)
        self.assertEqual(summary["num_missing_m"], 2)
        self.assertEqual(summary["leaks_per_million_tier1_m"], 4 / 12 * 1e6)
        self.assertAlmostEqual(sum(summary[f"prop_{c}_m"] for c in ["host", "microbial", "unclassified", "filtered", "missing"]), 1)


class PairedMapping(unittest.TestCase):
    def test_supplementary_alignments_count_for_their_own_mate(self):
        # mate 1 aligns 100 of 200 bases; mate 2 aligns 50 bases, plus a 150 base supplementary piece. The pair is
        # described by mate 1 (the longer primary alignment), so only mate 1's pieces count: 0.5, not 1.25
        evaluate.human_contigs.clear()
        evaluate.human_contigs.update(evaluate.load_ref_bed(REF_BED))
        seq, qual = "A" * 200, "I" * 200
        sam = (f"@SQ\tSN:{CHR1}\tLN:248387328\n"
               f"p\t65\t{CHR1}\t100\t60\t100M100S\t=\t5000\t0\t{seq}\t{qual}\tNM:i:0\tde:f:0\n"
               f"p\t129\t{CHR1}\t5000\t60\t50M150S\t=\t100\t0\t{seq}\t{qual}\tNM:i:0\tde:f:0\n"
               f"p\t2177\t{CHR1}\t9000\t60\t50H150M\t=\t100\t0\t{'A' * 150}\t{'I' * 150}\tNM:i:0\tde:f:0\n")
        with tempfile.TemporaryDirectory() as tmp:
            df = evaluate.load_map_info_from_sam(write(os.path.join(tmp, "p.sam"), sam))
        self.assertEqual(df.shape[0], 1)
        self.assertEqual(df["mates_mapped"].iloc[0], 2)
        self.assertEqual(df["n_supplementary"].iloc[0], 0)
        self.assertAlmostEqual(df["total_aligned_prop"].iloc[0], 0.5)

    def test_a_pair_is_described_by_its_higher_scoring_mate(self):
        # mate 1 aligns longer but to a fungus with a low score; mate 2 aligns to chr1 with the higher score. Tier 2
        # and map_state both describe the pair by mate 2
        evaluate.human_contigs.clear()
        evaluate.human_contigs.update(evaluate.load_ref_bed(REF_BED))
        seq, qual = "A" * 150, "I" * 150
        sam = (f"@SQ\tSN:{CHR1}\tLN:248387328\n@SQ\tSN:{FUNGUS}\tLN:230218\n"
               f"p\t65\t{FUNGUS}\t100\t60\t150M\t=\t5000\t0\t{seq}\t{qual}\tNM:i:20\tAS:i:100\tde:f:0.1\n"
               f"p\t129\t{CHR1}\t5000\t60\t140M10S\t=\t100\t0\t{seq}\t{qual}\tNM:i:0\tAS:i:280\tde:f:0\n")
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "p.sam"), sam)
            df = evaluate.load_map_info_from_sam(path)
            details = evaluate.load_alignment_details([path])
        self.assertEqual(df["ref"].iloc[0], CHR1)
        self.assertEqual(df["mates_mapped"].iloc[0], 2)
        self.assertEqual(details["human_aln_ref"].iloc[0], CHR1)


CHR17 = "NC_060941.1"


def supplementary(read_id, ref, start, end, length, reverse=False):
    """A supplementary record (hard clipped, as minimap2 writes them) aligning read bases [start, end) of a read of
    length bases; a reverse strand CIGAR runs from the end of the read."""
    left, right = (length - end, start) if reverse else (start, length - end)
    cigar = (f"{left}H" if left else "") + f"{end - start}M" + (f"{right}H" if right else "")
    seq = "A" * (end - start)
    return (f"{read_id}\t{2048 + (16 if reverse else 0)}\t{ref}\t1000\t60\t{cigar}\t*\t0\t0\t{seq}\t{'I' * len(seq)}"
            f"\tNM:i:0\tAS:i:{end - start}\tde:f:0\n")


class HumanAlignedBases(unittest.TestCase):
    """human_aligned_bases / human_aligned_frac: the union of the read's primary and supplementary pieces on human
    contigs."""

    def setUp(self):
        evaluate.human_contigs.clear()
        evaluate.human_contigs.update(evaluate.load_ref_bed(REF_BED))

    def load(self, sam):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "a.sam"), sam)
            return evaluate.load_alignment_details([path]).set_index("read_id"), \
                evaluate.load_map_info_from_sam(path).set_index("read_id")

    def test_union_length(self):
        self.assertEqual(evaluate.union_length([]), 0)
        self.assertEqual(evaluate.union_length([(0, 10), (5, 20), (30, 40), (35, 38)]), 30)
        self.assertEqual(evaluate.union_length([(10, 20), (0, 10)]), 20)  # touching, not overlapping

    def test_long_read_with_many_supplementary_pieces(self):
        # Like a read of the HPRC preview (12,286 bp): the primary aligns 443 bp of chr17 (3.6%), and 29 supplementary
        # pieces add 12,822 bp: 28 overlapping 450 bp pieces on chr17 (every other one on the reverse strand) and
        # one 222 bp piece on a non-human contig. total_aligned_prop adds them all, overlaps and the non-human piece
        # too: 1.08. human_aligned_frac counts each read base once, on human contigs only: 11,963 / 12,286 = 0.974.
        n = 12286
        sam = (f"@SQ\tSN:{CHR17}\tLN:84276897\n@SQ\tSN:{FUNGUS}\tLN:230218\n"
               f"long\t0\t{CHR17}\t5000\t60\t443M{n - 443}S\t*\t0\t0\t{'A' * n}\t{'I' * n}\tNM:i:0\tAS:i:443\tde:f:0\n")
        for i in range(28):
            start = 443 + i * 410
            sam += supplementary("long", CHR17, start, start + 450, n, reverse=i % 2 == 1)
        sam += supplementary("long", FUNGUS, n - 222, n, n)
        details, primaries = self.load(sam)
        p = primaries.loc["long"]
        self.assertEqual((p["mapped_length"], p["n_supplementary"], p["supp_aligned_length"]), (443, 29, 12822))
        self.assertAlmostEqual(p["mapped_prop"], 443 / n)
        self.assertAlmostEqual(p["total_aligned_prop"], (443 + 12822) / n)
        self.assertAlmostEqual(round(p["total_aligned_prop"], 2), 1.08)
        d = details.loc["long"]
        self.assertEqual(d["human_aligned_bases"], 443 + 27 * 410 + 450)
        self.assertAlmostEqual(d["human_aligned_frac"], 11963 / n)
        self.assertLessEqual(d["human_aligned_frac"], 1)

    def test_secondary_and_non_human_pieces_do_not_count(self):
        sam = (f"@SQ\tSN:{CHR1}\tLN:248387328\n@SQ\tSN:{FUNGUS}\tLN:230218\n"
               # non-human primary, a human supplementary of 50 bases, a human secondary of 180
               f"r\t0\t{FUNGUS}\t100\t60\t150M50S\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:0\tAS:i:300\tde:f:0\n"
               + supplementary("r", CHR1, 150, 200, 200) +
               f"r\t256\t{CHR1}\t900\t0\t180M20S\t*\t0\t0\t*\t*\tNM:i:9\tAS:i:300\tde:f:0.05\n"
               f"f\t0\t{FUNGUS}\t100\t60\t200M\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:0\tAS:i:400\tde:f:0\n")
        details, _ = self.load(sam)
        self.assertEqual(details.loc["r", "human_aligned_bases"], 50)
        self.assertAlmostEqual(details.loc["r", "human_aligned_frac"], 0.25)
        self.assertEqual(details.loc["f", "human_aligned_bases"], 0)

    def test_pair_takes_the_mate_with_more_human_bases(self):
        seq, qual = "A" * 200, "I" * 200
        sam = (f"@SQ\tSN:{CHR1}\tLN:248387328\n"
               f"p\t65\t{CHR1}\t100\t60\t100M100S\t=\t5000\t0\t{seq}\t{qual}\tNM:i:0\tAS:i:200\tde:f:0\n"
               f"p\t129\t{CHR1}\t5000\t60\t150M50S\t=\t100\t0\t{seq}\t{qual}\tNM:i:0\tAS:i:100\tde:f:0\n")
        details, _ = self.load(sam)
        self.assertEqual(details.loc["p", "human_aligned_bases"], 150)
        self.assertAlmostEqual(details.loc["p", "human_aligned_frac"], 0.75)

    def test_unmapped_is_zero_and_not_mapped_is_empty(self):
        df = pd.DataFrame({"read_id": ["a", "b"]})
        df = evaluate.add_map_state(df, 0.5, 10, pd.Series([True, False]))
        self.assertEqual(df["human_aligned_bases"].iloc[0], 0)
        self.assertTrue(pd.isna(df["human_aligned_bases"].iloc[1]))


class AlignmentTable(unittest.TestCase):
    def test_ref_names_come_from_the_bed(self):
        seq, qual = "A" * 100, "I" * 100
        sam = (f"@SQ\tSN:{CHR1}\tLN:248387328\n@SQ\tSN:{EBV}\tLN:171823\n"
               f"r1\t0\t{CHR1}\t100\t60\t100M\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tde:f:0\n"
               f"r2\t0\t{EBV}\t100\t60\t100M\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tde:f:0\n")
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, os.path.join(BIN, "alignment_table.py"), "--sam",
                            write(os.path.join(tmp, "u.sam"), sam), "--ref_bed", REF_BED, "--out",
                            os.path.join(tmp, "t.csv")], check=True, capture_output=True)
            table = pd.read_csv(os.path.join(tmp, "t.csv")).set_index("read_id")
        self.assertEqual(table.loc["r1", "ref_name"], "chr1")
        self.assertEqual(table.loc["r2", "ref_name"], "EBV")


class EndToEnd(unittest.TestCase):
    """evaluate.py on a tiny Charon report: one human leak on chr1, one microbial read on a fungal contig."""

    def run_evaluate(self, *extra, extra_quals="", use_quals=True, extra_report="", extra_blast="", complexity=None,
                     tables=None):
        seq, qual = "A" * 200, "I" * 200
        sam = (f"@SQ\tSN:{CHR1}\tLN:248387328\n@SQ\tSN:{FUNGUS}\tLN:230218\n"
               f"leak\t0\t{CHR1}\t100\t60\t200M\t*\t0\t0\t{seq}\t{qual}\tNM:i:2\tde:f:0.01\n"
               f"fungal\t0\t{FUNGUS}\t100\t60\t200M\t*\t0\t0\t{seq}\t{qual}\tNM:i:2\tde:f:0.01\n")
        report = ("C\tleak\tmicrobial\t200\t10\t20\t30\t0.4\thuman:1:0.1:0.1:0.01 microbial:9:0.9:0.9:1 \n"
                  "C\tfungal\tmicrobial\t200\t10\t20\t30\t0.4\thuman:1:0.1:0.1:0.01 microbial:9:0.9:0.9:1 \n"
                  "C\thost\thuman\t200\t10\t20\t30\t0.4\thuman:9:0.9:0.9:1 microbial:1:0.1:0.1:0.01 \n"
                  "F\tshort\t\t100\t0\t5\t0\tNA\tfilter:too_short\n") + extra_report
        blast = "searched\tleak\nall\t" + BlastSearched.HIT.format("leak") + "\n" + extra_blast
        quals = "read_id\tlength\tmean_q\nleak\t200\t20\nfungal\t200\t20\nhost\t200\t20\nshort\t100\t5\n" + extra_quals
        with tempfile.TemporaryDirectory() as tmp:
            files = {name: write(os.path.join(tmp, name), text) for name, text in [
                ("report.out", report), ("microbial.sam", sam), ("host.sam", ""), ("sampled.txt", ""),
                ("blast.txt", blast), ("quals.tsv", quals)]}
            quals_args = ["--read_quals", files["quals.tsv"]] if use_quals else []
            if complexity is not None:
                quals_args += ["--complexity", write(os.path.join(tmp, "complexity.tsv"), complexity)]
            subprocess.run([sys.executable, os.path.join(BIN, "evaluate.py"), "-i", files["report.out"],
                            "--microbial_sam", files["microbial.sam"], "--host_sam", files["host.sam"],
                            "--host_sampled_ids", files["sampled.txt"],
                            "--blast_result", files["blast.txt"], "--classifier", "charon", "--sample_id", "s",
                            "--ref_bed", REF_BED, "--min_blast_cov", "50", "--min_blast_pident", "70",
                            *quals_args, "--min_eval_qual", "10", "-p", "s_charon", *extra],
                           cwd=tmp, check=True, capture_output=True)
            if tables is not None:
                # the per-read tables, by kind: full (CSV) and leaks (parquet or gzipped CSV)
                tables["full"] = pd.read_csv(os.path.join(tmp, "s_charon_full.csv")).set_index("read_id")
                leaks = [f for f in os.listdir(tmp) if f.startswith("s_charon_leaks.")][0]
                path = os.path.join(tmp, leaks)
                tables["leaks"] = (pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path)) \
                    .set_index("read_id")
                tables["calls"] = read_table(os.path.join(tmp, "s_charon_calls")).set_index("read_id")
            with open(os.path.join(tmp, "s_charon_summary.csv")) as f:
                return next(csv.DictReader(f))

    def test_run(self):
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman")
        self.assertEqual(summary["num_reads_charon"], "4")
        self.assertEqual(summary["num_filtered_charon"], "1")
        self.assertEqual(summary["num_leak_tier1_charon"], "2")
        self.assertEqual(summary["num_leak_tier2_charon"], "1")  # the fungal read is not a leak
        self.assertEqual(summary["num_leak_tier3_charon"], "1")
        self.assertEqual(summary["blast_complete_charon"], "True")
        self.assertEqual(summary["num_microbial_map_host_charon"], "1")
        self.assertEqual(summary["num_reads_pass_charon"], "3")
        self.assertEqual(summary["num_leak_tier2_pass_charon"], "1")
        # the non-human search ran and found nothing for the leak, so it is human-specific
        self.assertEqual(summary["num_leak_tier4_charon"], "1")

    def test_tier4_not_assessed_without_nonhuman_search(self):
        summary = self.run_evaluate("--no_host_mapping")
        self.assertEqual(summary["num_leak_tier3_charon"], "1")
        self.assertEqual(summary["num_leak_tier4_charon"], "")
        self.assertEqual(summary["prop_searched_leak_tier4_charon"], "")

    # a kept read which maps nowhere, searched with --blast_unmapped, with a human hit and no non-human one
    UNMAPPED = dict(extra_report="C\tnowhere\tmicrobial\t200\t10\t20\t30\t0.4\thuman:1:0.1:0.1:0.01 microbial:9:0.9:0.9:1 \n",
                    extra_quals="nowhere\t200\t20\n")

    def test_tier1a_with_blast_unmapped(self):
        blast = "searched\tnowhere\nall\t" + BlastSearched.HIT.format("nowhere") + "\n"
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman", "--blast_unmapped", extra_blast=blast,
                                    **self.UNMAPPED)
        self.assertEqual(summary["num_kept_unmapped_charon"], "1")
        self.assertEqual(summary["num_kept_unmapped_blast_searched_charon"], "1")
        self.assertEqual(summary["blast_unmapped_complete_charon"], "True")
        self.assertEqual(summary["num_leak_tier1a_charon"], "1")
        self.assertEqual(summary["num_leak_tier1a_specific_charon"], "1")
        # beside the chain: the tier 2-4 counts are those of the mapped leak only
        self.assertEqual(summary["num_leak_tier2_charon"], "1")
        self.assertEqual(summary["num_leak_tier1_charon"], "3")

    def test_human_aligned_bases_and_guard_escape(self):
        # the leak aligns all 200 bases to chr1; the fungal read none to a human contig; the unmapped read has a
        # passing human BLAST hit (95% coverage of 200 bases), counted apart; "lowc" is released with compression 0.2
        # (below the guard's 0.25) and a microbial-unique share of 0.9 (not below 0.3), so it escaped the guard
        blast = "searched\tnowhere\nall\t" + BlastSearched.HIT.format("nowhere") + "\n"
        lowc = "C\tlowc\tmicrobial\t200\t10\t20\t30\t0.2\thuman:1:0.1:0.1:0.01 microbial:9:0.9:0.9:1 \n"
        tables = {}
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman", "--blast_unmapped", extra_blast=blast,
                                    extra_report=self.UNMAPPED["extra_report"] + lowc,
                                    extra_quals=self.UNMAPPED["extra_quals"] + "lowc\t200\t20\n", tables=tables)
        for kind in ("full", "leaks"):
            t = tables[kind]
            self.assertEqual(t.loc["leak", "human_aligned_bases"], 200)
            self.assertAlmostEqual(t.loc["leak", "human_aligned_frac"], 1.0)
            self.assertEqual(t.loc["fungal", "human_aligned_bases"], 0)
            self.assertEqual(t.loc["nowhere", "human_aligned_bases"], 0)  # mapped, aligned nowhere
            self.assertAlmostEqual(t.loc["nowhere", "blast_human_aligned_bases"], 190)
            self.assertTrue(pd.isna(t.loc["leak", "blast_human_aligned_bases"]))  # it has a human alignment
            self.assertEqual(t.loc["lowc", "guard_escape"], True)
            self.assertEqual(t.loc["leak", "guard_escape"], False)
        # the host read was not mapped (--no_host_mapping) and was not released
        self.assertTrue(pd.isna(tables["full"].loc["host", "human_aligned_bases"]))
        self.assertTrue(pd.isna(tables["full"].loc["host", "guard_escape"]))
        self.assertEqual(summary["num_guard_escape_charon"], "1")

    def test_tier1a_empty_without_blast_unmapped(self):
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman", **self.UNMAPPED)
        self.assertEqual(summary["num_kept_unmapped_charon"], "")
        self.assertEqual(summary["num_leak_tier1a_charon"], "")

    def test_tier1a_incomplete_search(self):
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman", "--blast_unmapped", **self.UNMAPPED)
        self.assertEqual(summary["num_kept_unmapped_charon"], "1")
        self.assertEqual(summary["num_kept_unmapped_blast_searched_charon"], "0")
        self.assertEqual(summary["blast_unmapped_complete_charon"], "False")
        self.assertEqual(summary["num_leak_tier1a_charon"], "0")

    def test_complexity_of_kept_reads(self):
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman",
                                    complexity="read_id\tcompression\nleak\t0.2\nfungal\t0.4\n")
        self.assertAlmostEqual(float(summary["median_compression_kept_charon"]), 0.3)
        self.assertAlmostEqual(float(summary["median_compression_tier2_charon"]), 0.2)
        self.assertEqual(summary["median_compression_tier1a_charon"], "")

    def test_gc_of_kept_reads_in_per_read_tables(self):
        tables = {}
        self.run_evaluate("--no_host_mapping", "--blast_nonhuman", tables=tables,
                          complexity="read_id\tcompression\tgc\nleak\t0.2\t0.4\nfungal\t0.4\t\n")
        for kind in ("calls", "leaks"):  # _full.csv is written before the complexity is added
            self.assertAlmostEqual(tables[kind].loc["leak", "read_gc"], 0.4, msg=kind)
            self.assertAlmostEqual(tables[kind].loc["leak", "read_compression"], 0.2, msg=kind)
            self.assertTrue(pd.isna(tables[kind].loc["fungal", "read_gc"]), msg=kind)
        self.assertTrue(pd.isna(tables["calls"].loc["host", "read_gc"]))  # not kept: no complexity row

    def test_old_complexity_file_without_gc_still_merges(self):
        tables = {}
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman", tables=tables,
                                    complexity="read_id\tcompression\nleak\t0.2\nfungal\t0.4\n")
        self.assertAlmostEqual(float(summary["median_compression_kept_charon"]), 0.3)
        self.assertAlmostEqual(tables["calls"].loc["leak", "read_compression"], 0.2)
        self.assertIn("read_gc", tables["calls"].columns)
        self.assertTrue(tables["calls"]["read_gc"].isna().all())

    def test_blast_coordinates_in_leaks_table(self):
        tables = {}
        extra = "nonhuman\t" + "\t".join(["leak", "MT_x", "Bos taurus", "9913", "11", "110", "1e-20", "90.0", "100",
                                           "100.0", "50", "21", "120"]) + "\n"
        self.run_evaluate("--no_host_mapping", "--blast_nonhuman", extra_blast=extra, tables=tables)
        leak = tables["leaks"].loc["leak"]
        self.assertEqual((leak["nonhuman_acc"], leak["nonhuman_hit"], leak["nonhuman_qstart"], leak["nonhuman_qend"]),
                         ("MT_x", "MT_x:11-110", 21, 120))
        self.assertEqual(leak["human_acc"], "acc1")
        self.assertTrue(pd.isna(leak["human_qstart"]))   # the human hit is an old 11-column line

    def test_input_read_missing_from_output(self):
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman", extra_quals="lost\t500\t25\n")
        self.assertEqual(summary["num_reads_charon"], "5")
        self.assertEqual(summary["num_missing_charon"], "1")
        self.assertEqual(summary["num_missing_pass_charon"], "1")
        self.assertEqual(summary["num_reads_pass_charon"], "4")

    def test_pass_columns_written_without_read_qualities(self):
        summary = self.run_evaluate("--no_host_mapping", "--blast_nonhuman", use_quals=False)
        self.assertEqual(summary["num_reads_charon"], "4")
        self.assertEqual(summary["num_leak_tier2_pass_charon"], "")
        self.assertEqual(summary["leaks_per_million_tier2_pass_charon"], "")

    def test_empty_host_sample(self):
        # host mapping on, but the random sample of host reads came out empty: nothing was evaluated
        summary = self.run_evaluate("--blast_nonhuman")
        self.assertEqual(summary["num_host_charon"], "1")
        self.assertEqual(summary["num_host_sampled_charon"], "0")
        self.assertEqual(summary["num_host_unmapped_charon"], "0")
        self.assertEqual(summary["prop_host_unmapped_charon"], "")


class ReadComplexity(unittest.TestCase):
    def test_low_complexity_compresses_more(self):
        import random
        random.seed(1)
        diverse = "".join(random.choice("ACGT") for _ in range(1000))
        with tempfile.TemporaryDirectory() as tmp:
            fq = write(os.path.join(tmp, "k.fq"), f"@low/1\n{'A' * 1000}\n+\n{'I' * 1000}\n"
                                                    f"@high/1\n{diverse}\n+\n{'I' * 1000}\n")
            out = os.path.join(tmp, "c.tsv.gz")
            subprocess.run([sys.executable, os.path.join(BIN, "read_complexity.py"), "-o", out, fq],
                           check=True, capture_output=True)
            table = pd.read_csv(out, sep="\t").set_index("read_id")
        self.assertEqual(sorted(table.index), ["high", "low"])
        self.assertLess(table.loc["low", "compression"], 0.1)
        self.assertGreater(table.loc["high", "compression"], 0.25)


    def run_complexity(self, *fastqs):
        with tempfile.TemporaryDirectory() as tmp:
            paths = [write(os.path.join(tmp, f"k{i}.fq"), text) for i, text in enumerate(fastqs)]
            out = os.path.join(tmp, "c.tsv.gz")
            subprocess.run([sys.executable, os.path.join(BIN, "read_complexity.py"), "-o", out, *paths],
                           check=True, capture_output=True)
            return pd.read_csv(out, sep="\t").set_index("read_id")

    def test_gc_of_known_sequence(self):
        # GGCCAT plus lower case and N: 4 of 6 ACGT bases are G or C; N and the other symbol are ignored
        table = self.run_complexity("@a\nGGcaNTcR\n+\nIIIIIIII\n@b\nATATATAT\n+\nIIIIIIII\n")
        self.assertEqual(list(table.columns), ["compression", "gc"])
        self.assertAlmostEqual(table.loc["a", "gc"], 4 / 6, places=4)
        self.assertAlmostEqual(table.loc["b", "gc"], 0.0)

    def test_gc_of_n_only_read_is_empty(self):
        table = self.run_complexity("@n\nNNNNNN\n+\nIIIIII\n@g\nGGGG\n+\nIIII\n")
        self.assertTrue(pd.isna(table.loc["n", "gc"]))
        self.assertAlmostEqual(table.loc["g", "gc"], 1.0)

    def test_gc_of_pair_is_over_both_mates(self):
        # mate 1 all G (4), mate 2 all A (4 + 4): one row, 4 of 12
        table = self.run_complexity("@p/1\nGGGG\n+\nIIII\n", "@p/2\nAAAAAAAA\n+\nIIIIIIII\n")
        self.assertEqual(list(table.index), ["p"])
        self.assertAlmostEqual(table.loc["p", "gc"], 4 / 12, places=4)


class SampledIds(unittest.TestCase):
    def test_omitted_and_empty_files_differ(self):
        self.assertIsNone(evaluate.load_sampled_ids(None))
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(evaluate.load_sampled_ids(write(os.path.join(tmp, "empty.txt"), "")), set())
            self.assertEqual(evaluate.load_sampled_ids(write(os.path.join(tmp, "two.txt"), "a\nb\n")), {"a", "b"})


if __name__ == "__main__":
    unittest.main()


def read_table(prefix):
    """A per-read table written by evaluate.write_table (parquet, or gzipped CSV without pyarrow)."""
    if os.path.exists(prefix + ".parquet"):
        return pd.read_parquet(prefix + ".parquet")
    return pd.read_csv(prefix + ".csv.gz")


# a SAM with secondary records (minimap2 --secondary=yes -N 5): SEQ is * for them, and MAPQ 0
SEQ, QUAL = "A" * 200, "I" * 200
MAP_STATE_SAM = (
    f"@SQ\tSN:{CHR1}\tLN:248387328\n@SQ\tSN:{FUNGUS}\tLN:230218\n"
    # good human primary, a non-human secondary
    f"both_good\t0\t{CHR1}\t100\t60\t200M\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:2\tAS:i:380\tde:f:0.01\n"
    f"both_good\t256\t{FUNGUS}\t500\t0\t150M50S\t*\t0\t0\t*\t*\tNM:i:15\tAS:i:200\tde:f:0.1\n"
    # human with low MAPQ, and human with a short alignment: weak
    f"weak_mapq\t0\t{CHR1}\t100\t3\t200M\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:2\tAS:i:380\tde:f:0.01\n"
    f"weak_short\t16\t{CHR1}\t100\t60\t50M150S\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:0\tAS:i:100\tde:f:0.0\n"
    f"good\t0\t{CHR1}\t100\t60\t200M\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:0\tAS:i:400\tde:f:0.0\n"
    # non-human only, and a non-human primary with a human secondary (MAPQ 0, so the human alignment is weak)
    f"fungal\t0\t{FUNGUS}\t100\t60\t200M\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:2\tAS:i:380\tde:f:0.01\n"
    f"both_weak\t0\t{FUNGUS}\t100\t60\t200M\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:2\tAS:i:380\tde:f:0.01\n"
    f"both_weak\t256\t{CHR1}\t900\t0\t180M20S\t*\t0\t0\t*\t*\tNM:i:9\tAS:i:300\tde:f:0.05\n")


class MapState(unittest.TestCase):
    def setUp(self):
        evaluate.human_contigs.clear()
        evaluate.human_contigs.update(evaluate.load_ref_bed(REF_BED))

    def details(self):
        with tempfile.TemporaryDirectory() as tmp:
            sam = write(os.path.join(tmp, "m.sam"), MAP_STATE_SAM)
            details = evaluate.load_alignment_details([sam])
            primaries = evaluate.load_map_info_from_sam(sam)
        ids = ["both_good", "weak_mapq", "weak_short", "good", "fungal", "both_weak", "nowhere"]
        df = pd.DataFrame({"read_id": ids}).merge(details, how="left", on="read_id")
        df = evaluate.add_map_state(df, 0.5, 10, pd.Series(True, index=df.index))
        return df.set_index("read_id"), primaries.set_index("read_id")

    def test_states(self):
        df, _ = self.details()
        self.assertEqual(df["map_state"].to_dict(), {
            "both_good": "both", "weak_mapq": "human_weak", "weak_short": "human_weak", "good": "human_good",
            "fungal": "non_human", "both_weak": "both", "nowhere": "unmapped"})
        self.assertEqual(df.loc["both_good", "human_aln_good"], True)
        self.assertEqual(df.loc["both_weak", "human_aln_good"], False)
        self.assertTrue(pd.isna(df.loc["fungal", "human_aln_good"]))

    def test_best_alignments(self):
        df, _ = self.details()
        row = df.loc["both_good"]
        self.assertEqual((row["human_aln_type"], row["nonhuman_aln_type"]), ("primary", "secondary"))
        self.assertEqual(row["human_aln_ref_name"], "chr1")
        self.assertEqual(row["nonhuman_aln_ref_name"], "non-human")
        self.assertEqual((row["nonhuman_aln_pos"], row["nonhuman_aln_mapq"], row["nonhuman_aln_length"]), (500, 0, 150))
        self.assertAlmostEqual(row["nonhuman_aln_prop"], 0.75)  # read length from the CIGAR, as SEQ is *
        self.assertAlmostEqual(row["nonhuman_aln_identity"], 0.9)
        self.assertAlmostEqual(row["human_aln_identity"], 0.99)
        self.assertEqual(df.loc["both_weak", "human_aln_type"], "secondary")
        self.assertAlmostEqual(df.loc["weak_short", "human_aln_prop"], 0.25)

    def test_secondary_records_do_not_change_the_primary_mapping(self):
        # flag 256 is ignored for ref, MAPQ, mates and the tiers; a secondary-only read cannot exist
        _, primaries = self.details()
        self.assertEqual(primaries.loc["both_good", "ref"], CHR1)
        self.assertEqual(primaries.loc["both_good", "mates_mapped"], 1)
        self.assertEqual(primaries.loc["both_good", "n_supplementary"], 0)
        self.assertEqual(primaries.loc["both_weak", "ref"], FUNGUS)
        self.assertEqual(primaries.loc["both_weak", "mapq"], 60)

    def test_human_good_is_tier2_for_single_end_reads(self):
        df, primaries = self.details()
        df = df.join(primaries[["ref", "total_aligned_prop", "mapq", "mapped_length"]])
        df["classification"] = "microbial"
        df["unmapped"] = df["mapped_length"].isna()
        df = evaluate.add_leak_tiers(df.reset_index(), 50, 70, 1.1, 0.5, 10).set_index("read_id")
        # a single-end read's human primary passes tier 2 exactly when human_aln_good says so
        good_primary = (df["human_aln_type"] == "primary") & (df["human_aln_good"] == True)  # noqa: E712
        self.assertEqual(good_primary.tolist(), (df["leak_tier"] >= 2).tolist())
        self.assertEqual(sorted(df.index[df["leak_tier"] >= 2]), ["both_good", "good"])

    def test_blast_population(self):
        # non-human contig reads are not searched; weak human alignments and "both" are; unmapped with --blast_unmapped
        df, _ = self.details()
        df["classification"] = "microbial"
        with_unmapped = evaluate.blast_population(df, True)
        self.assertEqual(sorted(df.index[with_unmapped]),
                         ["both_good", "both_weak", "good", "nowhere", "weak_mapq", "weak_short"])
        self.assertFalse(evaluate.blast_population(df, False)["nowhere"])


class BlastSampled(unittest.TestCase):
    def test_sampled_lines_and_hit_locations(self):
        hit = BlastSearched.HIT.format("r")
        nonhuman = "\t".join(["r", "CP000001.1", "Escherichia coli", "562", "1", "100", "1e-40", "97.0", "100", "150.0",
                              "90"])
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "blast.txt"),
                         f"sampled\tr\tq4-7_len140+\nsearched\tr\nall\t{hit}\nnonhuman\t{nonhuman}\n"
                         "sampled\tp/1\tq0-4_len0-70\nsampled\tp/2\tq0-4_len0-70\nsearched\tp/1\nsearched\tp/2\n"
                         "searched\tplain\n")
            df = evaluate.collapse_mates(evaluate.load_blast_info(path), 50, 70, 1.1).set_index("read_id")
        self.assertTrue(df.loc["r", "blast_sampled"])
        self.assertEqual(df.loc["r", "blast_stratum"], "q4-7_len140+")
        self.assertEqual(df.loc["r", "human_hit"], "acc1:1-100")
        self.assertEqual(df.loc["r", "nonhuman_acc"], "CP000001.1")
        self.assertEqual(df.loc["r", "nonhuman_name"], "Escherichia coli")
        self.assertTrue(df.loc["p", "blast_sampled"])
        self.assertEqual(df.loc["p", "blast_stratum"], "q0-4_len0-70")
        self.assertFalse(df.loc["plain", "blast_sampled"])

    def test_filter_is_the_same_for_every_method(self):
        # passes_filter and filter_stratum come from the read's own quality and length, not from the method's call
        base = pd.DataFrame({"read_id": ["a", "b", "c"], "read_mean_q": [7.0, 6.9, 30.0],
                             "read_length": [140, 5000, 139], "human_bitscore": np.nan, "nonhuman_bitscore": np.nan,
                             "taxids": "", "blast_searched": False})
        tables = [evaluate.add_blast_scope(base.assign(classification=c, status=s), 7, 140)
                  for c, s in [("microbial", "C"), ("human", "C"), ("", "F")]]
        for t in tables:
            self.assertEqual(t["passes_filter"].tolist(), [True, False, False])
            self.assertEqual(t["filter_stratum"].tolist(), [None, "q4-7_len140+", "q7+_len70-140"])


class EndToEndScope(unittest.TestCase):
    """evaluate.py's per-read columns and strata table: a good leak, a weak human alignment, a non-human read and a
    filtered read in the BLAST sample."""

    def test_columns_and_strata(self):
        report = "".join(f"C\t{r}\tmicrobial\t200\t10\t20\t30\t0.4\thuman:1:0.1:0.1:0.01 microbial:9:0.9:0.9:1 \n"
                         for r in ["good", "weak_mapq", "fungal", "both_good", "lowq"])
        sam = MAP_STATE_SAM + f"lowq\t0\t{CHR1}\t100\t60\t200M\t*\t0\t0\t{SEQ}\t{QUAL}\tNM:i:2\tAS:i:380\tde:f:0.01\n"
        hit = BlastSearched.HIT
        blast = (f"searched\tgood\nall\t{hit.format('good')}\nsearched\tweak_mapq\nsearched\tboth_good\n"
                 f"sampled\tlowq\tq4-7_len140+\nsearched\tlowq\nall\t{hit.format('lowq')}\n")
        quals = ("read_id\tlength\tmean_q\ngood\t200\t20\nweak_mapq\t200\t20\nfungal\t200\t20\nboth_good\t200\t20\n"
                 "lowq\t200\t5\n")
        with tempfile.TemporaryDirectory() as tmp:
            files = {name: write(os.path.join(tmp, name), text) for name, text in [
                ("report.out", report), ("microbial.sam", sam), ("host.sam", ""), ("blast.txt", blast),
                ("quals.tsv", quals)]}
            subprocess.run([sys.executable, os.path.join(BIN, "evaluate.py"), "-i", files["report.out"],
                            "--microbial_sam", files["microbial.sam"], "--host_sam", files["host.sam"],
                            "--no_host_mapping", "--blast_nonhuman", "--blast_result", files["blast.txt"],
                            "--classifier", "charon", "--sample_id", "s", "--ref_bed", REF_BED,
                            "--min_blast_cov", "50", "--min_blast_pident", "70", "--read_quals", files["quals.tsv"],
                            "-p", "s_charon"], cwd=tmp, check=True, capture_output=True)
            leaks = read_table(os.path.join(tmp, "s_charon_leaks")).set_index("read_id")
            calls = read_table(os.path.join(tmp, "s_charon_calls")).set_index("read_id")
            strata = pd.read_csv(os.path.join(tmp, "s_charon_strata.csv")).set_index("stratum")
        for column in ["map_state", "human_aln_good", "passes_filter", "filter_stratum", "blast_searched",
                       "blast_sampled", "blast_stratum", "blast_any_hit", "human_bitscore", "human_qcov",
                       "human_pident", "nonhuman_bitscore", "human_hit", "nonhuman_acc", "nonhuman_name",
                       "blast_human_pass", "blast_human_specific", "human_aln_ref", "human_aln_mapq",
                       "nonhuman_aln_ref", "nonhuman_aln_type"]:
            self.assertIn(column, leaks.columns)
        self.assertEqual(leaks["map_state"].to_dict(), {"good": "human_good", "weak_mapq": "human_weak",
                                                        "fungal": "non_human", "both_good": "both",
                                                        "lowq": "human_good"})
        self.assertEqual(leaks.loc["lowq", "passes_filter"], False)
        self.assertEqual(leaks.loc["lowq", "filter_stratum"], "q4-7_len140+")
        self.assertTrue(leaks.loc["lowq", "blast_sampled"])
        self.assertTrue(leaks.loc["good", "blast_any_hit"])
        self.assertFalse(leaks.loc["weak_mapq", "blast_any_hit"])
        self.assertTrue(leaks.loc["good", "blast_human_specific"])
        self.assertEqual(calls.loc["fungal", "map_state"], "non_human")
        # the BLAST population: passing reads that are not non-human (3), and the filtered stratum's one read
        self.assertEqual(strata.loc["pass", "n_reads"], 3)
        self.assertEqual(strata.loc["pass", "n_searched"], 3)
        self.assertEqual(strata.loc["q4-7_len140+", "n_reads"], 1)
        self.assertEqual(strata.loc["q4-7_len140+", "n_sampled"], 1)
        self.assertEqual(strata.loc["q0-4_len0-70", "n_reads"], 0)


class TruthCheck(unittest.TestCase):
    def test_ids_and_table(self):
        truth = "good\tE_coli\nweak_mapq\thuman\nfungal\tS_cerevisiae\nnowhere\tB_subtilis\nkept\tE_coli\n"
        report = ("C\tgood\thuman\t200\t10\t20\t30\t0.4\t\n"           # microbial truth, removed as human
                  "C\tweak_mapq\thuman\t200\t10\t20\t30\t0.4\t\n"      # human truth, removed: agrees
                  "U\tfungal\t\t200\t10\t20\t30\t0.4\t\n"              # microbial truth, left unclassified
                  "F\tnowhere\t\t100\t0\t5\t0\tNA\tfilter:too_short\n"  # microbial truth, filtered out
                  "C\tkept\tmicrobial\t200\t10\t20\t30\t0.4\t\n")       # kept: investigated by evaluate.py
        deacon = "read_id\tclassification\ngood\thuman\nfungal\tmicrobial\nnowhere\tmicrobial\nkept\tmicrobial\n"
        blast = "searched\tgood\nall\t" + BlastSearched.HIT.format("good") + "\n"
        quals = "read_id\tlength\tmean_q\ngood\t200\t20\nfungal\t200\t20\nnowhere\t100\t5\nkept\t200\t20\n"
        script = os.path.join(BIN, "truth_check.py")
        with tempfile.TemporaryDirectory() as tmp:
            f = {name: write(os.path.join(tmp, name), text) for name, text in [
                ("truth.tsv", truth), ("charon.out", report), ("deacon.out", deacon), ("t.sam", MAP_STATE_SAM),
                ("blast.txt", blast), ("quals.tsv", quals)]}
            for method in ["charon", "deacon"]:
                subprocess.run([sys.executable, script, "ids", "--report", f[f"{method}.out"], "--classifier", method,
                                "--truth", f["truth.tsv"], "--out", os.path.join(tmp, f"{method}.ids")],
                               check=True, capture_output=True)
            with open(os.path.join(tmp, "charon.ids")) as h:
                self.assertEqual(sorted(h.read().split()), ["charon", "charon", "charon", "fungal", "good", "nowhere"])
            subprocess.run([sys.executable, script, "table", "--sample", "s", "--ids", os.path.join(tmp, "charon.ids"),
                            os.path.join(tmp, "deacon.ids"), "--truth", f["truth.tsv"], "--sam", f["t.sam"],
                            "--blast_result", f["blast.txt"], "--read_quals", f["quals.tsv"], "--ref_bed", REF_BED,
                            "--blast_nonhuman", "--blast_unmapped", "--min_blast_cov", "50", "--min_blast_pident", "70",
                            "--prefix", "s_truth_check"], cwd=tmp, check=True, capture_output=True)
            table = read_table(os.path.join(tmp, "s_truth_check")).set_index("read_id")
            strata = pd.read_csv(os.path.join(tmp, "s_truth_check_strata.csv")).set_index("stratum")
        self.assertEqual(sorted(table.index), ["fungal", "good", "nowhere"])
        self.assertEqual(table.loc["good", "not_kept_by"], "charon,deacon")
        self.assertEqual(table.loc["fungal", "not_kept_by"], "charon")
        self.assertEqual(table.loc["good", "truth"], "E_coli")
        self.assertEqual(table["map_state"].to_dict(), {"good": "human_good", "fungal": "non_human",
                                                        "nowhere": "unmapped"})
        self.assertTrue(table.loc["good", "blast_human_pass"])
        self.assertFalse(table.loc["nowhere", "passes_filter"])
        self.assertEqual(strata.loc["pass", "n_reads"], 1)
        self.assertEqual(strata.loc["q4-7_len70-140", "n_reads"], 1)
