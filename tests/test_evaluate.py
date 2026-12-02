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

    def run_evaluate(self, *extra, extra_quals="", use_quals=True, extra_report="", extra_blast="", complexity=None):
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


class SampledIds(unittest.TestCase):
    def test_omitted_and_empty_files_differ(self):
        self.assertIsNone(evaluate.load_sampled_ids(None))
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(evaluate.load_sampled_ids(write(os.path.join(tmp, "empty.txt"), "")), set())
            self.assertEqual(evaluate.load_sampled_ids(write(os.path.join(tmp, "two.txt"), "a\nb\n")), {"a", "b"})


if __name__ == "__main__":
    unittest.main()
