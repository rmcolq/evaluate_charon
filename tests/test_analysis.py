"""Tests of the analysis/ scripts on a small made-up pipeline output folder. Run from the repository root with

    python -m unittest discover -s tests
"""
import os
import subprocess
import sys
import tempfile
import unittest

import pandas as pd

ANALYSIS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis")
CHR1, CHR2, FUNGUS = "NC_060925.1", "NC_060926.1", "NC_001133.9"


def run(script, *args, cwd):
    return subprocess.run([sys.executable, os.path.join(ANALYSIS, script), *args], cwd=cwd, check=True,
                          capture_output=True, text=True)


def leaks_table():
    """Reads charon kept in sample S1: unmapped, fungal, a tier 2 leak and a tier 3 leak."""
    return pd.DataFrame({
        "read_id": ["unmapped", "fungal", "t2", "t3"],
        "classifier": "charon", "classification": "microbial",
        "ref": [None, FUNGUS, CHR1, CHR2], "ref_name": ["", "non-human", "chr1", "chr2"],
        "ref_start": [None, 10, 1_000_000, 5_000_000], "ref_end": [None, 210, 1_000_199, 5_000_199],
        "mapq": [None, 60, 60, 60], "divergence": [None, 0.01, 0.02, 0.02],
        "query_start": [None, 0, 0, 0], "query_end": [None, 200, 200, 180], "seq_length": [None, 200, 200, 200],
        "total_aligned_prop": [None, 1.0, 1.0, 0.9], "leak_tier": [1, 1, 2, 3],
        "unmapped": [True, False, False, False],
    })


class Analysis(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = os.path.join(self.tmp.name, "out")
        os.makedirs(os.path.join(self.out, "S1"))
        os.makedirs(os.path.join(self.out, "S2"))
        leaks_table().to_csv(os.path.join(self.out, "S1", "S1_charon_leaks.csv.gz"), index=False)
        pd.DataFrame({"read_id": ["h1", "h2/1", "m1", "m2", "m3"], "status": ["C", "C", "C", "U", "F"],
                      "classification": ["microbial", "human", "microbial", "", ""]}) \
            .to_csv(os.path.join(self.out, "S1", "S1_charon_calls.csv.gz"), index=False)
        for sample, reads, tier2 in (("S1", 1000, 1), ("S2", 3000, 5)):
            pd.DataFrame([{"sample_id": sample, "num_reads_charon": reads, "num_microbial_charon": 100,
                           "num_host_charon": reads - 100, "num_unclassified_charon": 0, "num_filtered_charon": 0,
                           "num_missing_charon": 0, "num_leak_tier1_charon": 100, "num_leak_tier2_charon": tier2,
                           "num_leak_tier3_charon": tier2, "num_leak_tier4_charon": 0,
                           "num_tier2_blast_searched_charon": tier2, "blast_complete_charon": True,
                           "leaks_per_million_tier2_charon": tier2 / reads * 1e6}]) \
                .to_csv(os.path.join(self.out, sample, f"{sample}_charon_summary.csv"), index=False)

    def tearDown(self):
        self.tmp.cleanup()

    def test_leak_regions_counts_only_leak_tiers(self):
        results = os.path.join(self.tmp.name, "lr")
        run("leak_regions.py", "--outdir", self.out, "--samples", "S1", "--classifiers", "charon",
            "--results", results, cwd=self.tmp.name)
        reads = pd.read_csv(os.path.join(results, "leak_reads.tsv"), sep="\t")
        self.assertEqual(sorted(reads["read_id"]), ["t2", "t3"])
        self.assertTrue((reads["destination"] == "T2T").all())
        summary = pd.read_csv(os.path.join(results, "leak_summary.tsv"), sep="\t").iloc[0]
        self.assertEqual((summary["reads_kept"], summary["unmapped"], summary["T2T"], summary["other_contaminant"]),
                         (4, 1, 2, 1))
        self.assertEqual((summary["tier2"], summary["tier3"], summary["tier4"]), (2, 1, 0))

        run("leak_regions.py", "--outdir", self.out, "--samples", "S1", "--classifiers", "charon", "--min_tier", "3",
            "--results", results, cwd=self.tmp.name)
        reads = pd.read_csv(os.path.join(results, "leak_reads.tsv"), sep="\t")
        self.assertEqual(list(reads["read_id"]), ["t3"])

    def test_combine_summaries_pools_samples(self):
        results = os.path.join(self.tmp.name, "cs")
        run("combine_summaries.py", "--outdir", self.out, "--results", results, cwd=self.tmp.name)
        per_sample = pd.read_csv(os.path.join(results, "per_sample.tsv"), sep="\t")
        self.assertEqual(sorted(per_sample["sample"]), ["S1", "S2"])
        self.assertIn("num_leak_tier2", per_sample.columns)
        totals = pd.read_csv(os.path.join(results, "method_totals.tsv"), sep="\t").iloc[0]
        self.assertEqual(totals["num_reads"], 4000)
        self.assertEqual(totals["num_leak_tier2"], 6)
        self.assertAlmostEqual(totals["leaks_per_million_tier2"], 6 / 4000 * 1e6)
        self.assertLess(totals["leaks_per_million_tier2_lo"], totals["leaks_per_million_tier2"])
        self.assertGreater(totals["leaks_per_million_tier2_hi"], totals["leaks_per_million_tier2"])
        self.assertAlmostEqual(totals["leaks_per_kept_tier2"], 6 / 200)
        self.assertTrue(totals["blast_complete_all_samples"])
        self.assertFalse(os.path.exists(os.path.join(results, "missing.tsv")))

    def test_combine_summaries_reports_missing_sample(self):
        # a second method with a summary for S1 only, as when its task failed on S2 and was ignored
        src = os.path.join(self.out, "S1", "S1_charon_summary.csv")
        with open(src) as f:
            text = f.read().replace("_charon", "_deacon")
        with open(os.path.join(self.out, "S1", "S1_deacon_summary.csv"), "w") as f:
            f.write(text)
        results = os.path.join(self.tmp.name, "cs_missing")
        proc = run("combine_summaries.py", "--outdir", self.out, "--results", results, cwd=self.tmp.name)
        gaps = pd.read_csv(os.path.join(results, "missing.tsv"), sep="\t")
        self.assertEqual(gaps.values.tolist(), [["deacon", "S2"]])
        self.assertIn("deacon: S2", proc.stderr)

    def test_score_truth(self):
        truth = os.path.join(self.tmp.name, "truth.tsv")
        # h1 and h2 are human (h2 a pair), m1-m3 microbial, m4 microbial but missing from the calls
        with open(truth, "w") as f:
            f.write("h1\thuman\nh2\thuman\nm1\tE.coli\nm2\tE.coli\nm3\tS.aureus\nm4\tS.aureus\n")
        results = os.path.join(self.tmp.name, "truth")
        run("score_truth.py", "--outdir", self.out, "--samples", "S1", "--classifiers", "charon",
            "--truth_tsv", truth, "--by_source", "--results", results, cwd=self.tmp.name)
        scores = pd.read_csv(os.path.join(results, "truth_scores.tsv"), sep="\t")
        cls = scores[scores["level"] == "class"].set_index("truth")
        self.assertEqual((cls.loc["human", "n_reads"], cls.loc["human", "n_kept"], cls.loc["human", "n_removed"]),
                         (2, 1, 1))
        self.assertEqual((cls.loc["microbial", "n_reads"], cls.loc["microbial", "n_kept"],
                          cls.loc["microbial", "n_unclassified"], cls.loc["microbial", "n_filtered"],
                          cls.loc["microbial", "n_missing"]), (4, 1, 1, 1, 1))
        self.assertAlmostEqual(cls.loc["microbial", "prop_kept"], 0.25)
        by_source = scores[scores["level"] == "source"].set_index("source")
        self.assertEqual(by_source.loc["E.coli", "n_kept"], 1)

    def test_resources_tell_methods_apart(self):
        trace = os.path.join(self.tmp.name, "execution_trace.txt")
        pd.DataFrame({
            "task_id": [1, 2, 3, 4],
            "process": ["evaluate_samples:evaluate_dehosting:charon:run_charon"] * 2 +
                       ["evaluate_samples:evaluate_dehosting:nohuman:run_nohuman", "x:minimap2_host"],
            "tag": ["S1 charon", "S1 charon_host_only", "S1", "S1 charon"],
            "name": ["a", "b", "c", "d"], "status": ["COMPLETED"] * 4, "exit": [0] * 4,
            "realtime": ["1h 30m", "20m 6s", "2h", "5m"], "%cpu": ["550.0%", "300.0%", "100.0%", "90.0%"],
            "peak_rss": ["14.2 GB", "5.3 GB", "9 GB", "8 GB"],
        }).to_csv(trace, sep="\t", index=False)
        results = os.path.join(self.tmp.name, "res")
        run("resources.py", "--trace", trace, "--results", results, cwd=self.tmp.name)
        table = pd.read_csv(os.path.join(results, "method_resources.tsv"), sep="\t").set_index("method")
        self.assertEqual(sorted(table.index), ["charon", "charon_host_only", "nohuman"])
        self.assertAlmostEqual(table.loc["charon", "median_hours"], 1.5)
        self.assertAlmostEqual(table.loc["charon_host_only", "median_peak_rss_gb"], 5.3)


if __name__ == "__main__":
    unittest.main()
