"""Tests of analysis/variant_sites.py (the known variant positions the released reads span) and of the columns it
adds to analysis/identifying_content.py. Run from the repository root with

    python -m unittest discover -s tests
"""
import gzip
import math
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ANALYSIS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis")
sys.path.insert(0, ANALYSIS)
import five_categories as fc  # noqa: E402
import identifying_content as ic  # noqa: E402
import variant_sites as vs  # noqa: E402

CHR1 = "NC_060925.1"   # T2T-CHM13v2.0 chr1, as the pipeline's tables name it


def kept_read(read_id, start=None, end=None, ref=CHR1, category_case="strong", passes=True, **extra):
    """A read a method kept, with a human alignment span where one is given (no span = unmapped)."""
    row = {"read_id": read_id, "classification": "microbial", "status": "C", "map_state": "human_good",
           "passes_filter": passes, "blast_sampled": False, "blast_searched": True, "blast_failed": False,
           "blast_nonhuman_run": True, "human_bitscore": np.nan, "human_qcov": np.nan, "human_pident": np.nan,
           "nonhuman_bitscore": np.nan, "read_length": 1000, "read_mean_q": 12.0,
           "human_aln_ref": ref, "human_aln_pos": start, "human_aln_end": end}
    if category_case == "strong":
        row.update(human_bitscore=500, human_qcov=95, human_pident=99)
    elif category_case == "cannot":
        row.update(map_state="unmapped", human_aln_ref="", human_aln_pos=None, human_aln_end=None)
    row.update(extra)
    return row


def categorised(rows):
    return fc.assign_categories(pd.DataFrame(rows), min_cov=80, min_pident=90, ratio=1.5)


def frequencies(rows):
    """A Frequencies object from (chrom, pos, ref, alt, af) rows, through the file format the script reads."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "af.tsv")
        with open(path, "w") as out:
            out.write("".join("\t".join(str(f) for f in row) + "\n" for row in rows))
        return vs.load_frequencies(path)


AF_ROWS = [("chr1", 100, "A", "G", 0.5),      # common
           ("chr1", 150, "C", "T", 0.002),    # rare
           ("chr1", 150, "C", "A", 0.02),     # the same position, a second allele: low_frequency wins (higher)
           ("chr1", 900, "G", "A", "."),      # no frequency
           ("chr1", 5000, "T", "C", 0.3),
           ("chr2", 100, "A", "G", 0.4)]


class Frequencies(unittest.TestCase):
    def test_positions_alleles_and_contig_names(self):
        f = frequencies(AF_ROWS + [("CHM13#0#chr1", 200, "A", "GG", 0.1)])   # not an SNV: left out
        self.assertEqual(f.n_positions, 5)
        self.assertEqual([p for p, _ in f.spanned("chr1", 1, 1000)], [100, 150, 900])
        self.assertAlmostEqual(dict(f.spanned("chr1", 150, 150))[150], 0.02)   # the highest of the two alleles
        self.assertTrue(math.isnan(dict(f.spanned("chr1", 900, 900))[900]))
        self.assertEqual(f.spanned("chr3", 1, 10 ** 9), [])

    def test_bare_and_accession_contig_names_are_one_contig(self):
        f = frequencies([("1", 100, "A", "G", 0.5), (CHR1, 300, "A", "G", 0.5)])
        self.assertEqual([p for p, _ in f.spanned("chr1", 1, 1000)], [100, 300])


class CountReads(unittest.TestCase):
    def count(self, rows, af_rows=AF_ROWS):
        reads = pd.DataFrame(rows)
        return vs.count_reads(reads, frequencies(af_rows)).set_index("read_id")

    def row(self, read_id, contig="chr1", start=None, end=None, category="strong_human", method="charon"):
        return {"sample": "S1", "method": method, "read_id": read_id, "category": category, "read_length": 1000,
                "contig": contig, "span_start": start, "span_end": end}

    def test_read_spanning_no_variant_is_zero_not_missing(self):
        out = self.count([self.row("none", start=200, end=800)])
        self.assertEqual(out.loc["none", "n_variant_sites"], 0)
        self.assertTrue(out.loc["none", "has_span"])
        self.assertEqual(out.loc["none", "expected_log10_lr"], 0.0)

    def test_read_spanning_several_variants(self):
        out = self.count([self.row("many", start=90, end=1000)])
        self.assertEqual(out.loc["many", "n_variant_sites"], 3)         # 100, 150, 900
        self.assertEqual(out.loc["many", "n_variant_sites_common"], 1)
        self.assertEqual(out.loc["many", "n_variant_sites_low_frequency"], 1)
        self.assertEqual(out.loc["many", "n_variant_sites_unknown_af"], 1)
        self.assertEqual(out.loc["many", "n_variant_sites_rare"], 0)
        self.assertEqual(out.loc["many", "span_bases"], 911)
        # 0.5 and 0.02 contribute; the position with no frequency does not
        expected = 0.5 * 1.5 * math.log10(1 / 0.5) + 0.02 * 1.98 * math.log10(1 / 0.02)
        self.assertAlmostEqual(out.loc["many", "expected_log10_lr"], expected)

    def test_span_ends_are_inclusive(self):
        out = self.count([self.row("edges", start=100, end=150), self.row("inside", start=101, end=149)])
        self.assertEqual(out.loc["edges", "n_variant_sites"], 2)
        self.assertEqual(out.loc["inside", "n_variant_sites"], 0)

    def test_read_without_a_human_alignment_is_apart_from_zero(self):
        out = self.count([self.row("unmapped", contig="", start=None, end=None)])
        self.assertFalse(out.loc["unmapped", "has_span"])
        self.assertTrue(pd.isna(out.loc["unmapped", "n_variant_sites"]))
        self.assertTrue(pd.isna(out.loc["unmapped", "span_bases"]))

    def test_frequency_binning_follows_the_edges(self):
        af = [("chr1", 10, "A", "G", 0.009), ("chr1", 20, "A", "G", 0.01), ("chr1", 30, "A", "G", 0.049),
              ("chr1", 40, "A", "G", 0.05), ("chr1", 50, "A", "G", 0.9)]
        out = self.count([self.row("r", start=1, end=100)], af)
        self.assertEqual((out.loc["r", "n_variant_sites_rare"], out.loc["r", "n_variant_sites_low_frequency"],
                          out.loc["r", "n_variant_sites_common"]), (1, 2, 2))

    def test_summary_counts_distinct_positions_and_reads(self):
        out = self.count([self.row("a", start=90, end=200), self.row("b", start=90, end=200),
                          self.row("c", start=5000, end=5000), self.row("d", contig="", start=None, end=None)])
        row = vs.summarise(out.reset_index())
        self.assertEqual((row["n_reads"], row["n_reads_with_span"], row["n_reads_without_span"]), (4, 3, 1))
        self.assertEqual(row["n_variant_sites"], 5)              # 2 + 2 + 1, a read at a time
        self.assertEqual(row["n_distinct_variant_sites"], 3)     # 100, 150, 5000
        self.assertEqual(row["n_reads_with_variant_site"], 3)
        self.assertEqual(row["n_distinct_variant_sites_common"], 2)


class Spans(unittest.TestCase):
    def test_span_columns_are_read_and_normalised(self):
        df = categorised([kept_read("a", start=10, end=20), kept_read("u", category_case="cannot")])
        s = vs.spans(df).set_index(df["read_id"].values)
        self.assertEqual((s.loc["a", "contig"], s.loc["a", "start"], s.loc["a", "end"]), ("chr1", 10, 20))
        self.assertTrue(pd.isna(s.loc["u", "start"]))

    def test_table_without_span_columns_gives_no_spans(self):
        df = categorised([kept_read("a", start=10, end=20)]).drop(columns=list(vs.SPAN_COLUMNS))
        self.assertTrue(vs.spans(df)["start"].isna().all())


class CommandLine(unittest.TestCase):
    """The script end to end on a made-up two-sample output folder, and identifying_content.py reading its table."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = os.path.join(self.tmp.name, "out")
        for sample in ("S1", "S2"):
            os.makedirs(os.path.join(self.out, sample))
            leaks = pd.DataFrame([kept_read("spans_two", start=90, end=200),
                                  kept_read("spans_none", start=2000, end=2500),
                                  kept_read("unmapped", category_case="cannot")])
            leaks.to_csv(os.path.join(self.out, sample, f"{sample}_charon_leaks.csv.gz"), index=False)
            pd.DataFrame([kept_read("spans_two", start=90, end=200)]) \
                .to_csv(os.path.join(self.out, sample, f"{sample}_deacon_leaks.csv.gz"), index=False)
            pd.DataFrame({"read_id": ["spans_two", "spans_none", "unmapped"], "status": "C",
                          "classification": "microbial", "read_length": 1000, "read_mean_q": 12.0,
                          "passes_filter": True}) \
                .to_csv(os.path.join(self.out, sample, f"{sample}_charon_calls.csv.gz"), index=False)
        self.af = os.path.join(self.tmp.name, "af.tsv")
        with open(self.af, "w") as out:
            out.write("".join("\t".join(str(f) for f in row) + "\n" for row in AF_ROWS))
        self.results = os.path.join(self.tmp.name, "res")

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self, name, *args):
        p = subprocess.run([sys.executable, os.path.join(ANALYSIS, name), *args], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr[-3000:])
        return p

    def test_counts_and_regions(self):
        self.run_script("variant_sites.py", "--outdir", self.out, "--methods", "charon", "deacon",
                        "--af_table", self.af, "--first_group_size", "1", "--results", self.results)
        per_sample = pd.read_csv(os.path.join(self.results, "variant_sites_per_sample.tsv"), sep="\t")
        r = per_sample[(per_sample["sample"] == "S1") & (per_sample["method"] == "charon")
                       & (per_sample["category_set"] == "possible_human")].iloc[0]
        self.assertEqual((r["n_reads"], r["n_reads_with_span"], r["n_reads_without_span"]), (3, 2, 1))
        self.assertEqual(r["n_distinct_variant_sites"], 2)       # 100 and 150, from spans_two
        self.assertEqual(r["n_distinct_variant_sites_common"], 1)
        self.assertEqual(r["af_source"], ic.AF_SOURCE)
        pooled = pd.read_csv(os.path.join(self.results, "variant_sites_pooled.tsv"), sep="\t")
        self.assertEqual(set(pooled["group"]), {"all", "first_1", "later_1"})
        both = pooled[(pooled["group"] == "all") & (pooled["method"] == "charon")
                      & (pooled["category_set"] == "possible_human")].iloc[0]
        self.assertEqual(both["n_distinct_variant_sites"], 4)    # summed over the two samples, each its own residue
        reads = pd.read_csv(os.path.join(self.results, "variant_sites_reads.tsv.gz"), sep="\t")
        spans_two = reads[(reads["read_id"] == "spans_two") & (reads["sample"] == "S1")
                          & (reads["method"] == "charon")].iloc[0]
        self.assertEqual(spans_two["variant_sites"], "chr1:100:common;chr1:150:low_frequency")
        contigs = os.path.join(self.tmp.name, "contigs.txt")
        with open(contigs, "w") as out:
            out.write("CHM13#0#chr1\n")
        spans = os.path.join(self.tmp.name, "spans.tsv")
        self.run_script("variant_sites.py", "regions", "--outdir", self.out, "--methods", "charon",
                        "--contigs", contigs, "--out", spans)
        written = pd.read_csv(spans, sep="\t", header=None)
        self.assertEqual(written[0].tolist(), ["CHM13#0#chr1", "CHM13#0#chr1"])   # the two spans, in the VCF's names
        self.assertEqual(sorted(written[1].tolist()), [90, 2000])

    def test_missing_frequencies_are_an_error_not_a_zero_count(self):
        p = subprocess.run([sys.executable, os.path.join(ANALYSIS, "variant_sites.py"), "--outdir", self.out,
                            "--af_table", os.path.join(self.tmp.name, "nowhere.tsv"), "--results", self.results],
                           capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("does not exist", p.stderr)
        empty = os.path.join(self.tmp.name, "empty.tsv")
        open(empty, "w").close()
        p = subprocess.run([sys.executable, os.path.join(ANALYSIS, "variant_sites.py"), "--outdir", self.out,
                            "--af_table", empty, "--results", self.results], capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("no SNV positions", p.stderr)

    def test_identifying_content_reads_the_per_read_table(self):
        self.run_script("variant_sites.py", "--outdir", self.out, "--methods", "charon", "--af_table", self.af,
                        "--results", self.results)
        table = os.path.join(self.results, "variant_sites_reads.tsv.gz")
        ic_results = os.path.join(self.tmp.name, "ic")
        self.run_script("identifying_content.py", "--outdir", self.out, "--methods", "charon",
                        "--variant_sites", table, "--results", ic_results)
        per_sample = pd.read_csv(os.path.join(ic_results, "identifying_per_sample.tsv"), sep="\t")
        r = per_sample[(per_sample["sample"] == "S1") & (per_sample["method"] == "charon")
                       & (per_sample["band_type"] == "all")
                       & (per_sample["category_set"] == "possible_human")].iloc[0]
        self.assertEqual(r["n_distinct_variant_sites_spanned"], 2)
        self.assertEqual(r["distinct_variant_sites_spanned_common"], 1)
        with gzip.open(os.path.join(ic_results, "identifying_reads.tsv.gz"), "rt") as handle:
            reads = pd.read_csv(handle, sep="\t")
        self.assertEqual(int(reads.set_index("read_id").loc["spans_two", "n_variant_sites_spanned"].max()), 2)

    def test_identifying_content_without_the_table_leaves_the_columns_empty(self):
        ic_results = os.path.join(self.tmp.name, "ic2")
        self.run_script("identifying_content.py", "--outdir", self.out, "--methods", "charon", "--results", ic_results)
        per_sample = pd.read_csv(os.path.join(ic_results, "identifying_per_sample.tsv"), sep="\t")
        self.assertTrue(per_sample["n_distinct_variant_sites_spanned"].isna().all())

    def test_identifying_content_refuses_a_table_that_is_not_one(self):
        wrong = os.path.join(self.tmp.name, "wrong.tsv")
        pd.DataFrame({"read_id": ["a"]}).to_csv(wrong, sep="\t", index=False)
        p = subprocess.run([sys.executable, os.path.join(ANALYSIS, "identifying_content.py"), "--outdir", self.out,
                            "--variant_sites", wrong, "--results", os.path.join(self.tmp.name, "ic3")],
                           capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("has no column", p.stderr)


if __name__ == "__main__":
    unittest.main()
