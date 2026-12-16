"""Tests of bin/check_vcf_query.sh, the completeness check of a bcftools/tabix read in modules/hprc_donors.nf (each
frequency VCF's region query in donor_af, and the donor's own SNVs in donor_snvs): a truncated result that exits 0
must fail, a complete one must pass, and a contig the file does not contain must not look like truncation.

    python -m unittest discover -s tests
"""
import os
import subprocess
import tempfile
import unittest

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin", "check_vcf_query.sh")


def write(path, text):
    with open(path, "w") as f:
        f.write(text)
    return path


def rows(contig, positions):
    """What the query returns: chrom, pos, ref, alt, af"""
    return "".join(f"{contig}\t{p}\tA\tG\t0.1\n" for p in positions)


def regions(contig, positions):
    return "".join(f"{contig}\t{p}\n" for p in positions)


class TestCheckAfQuery(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.positions = [1000 * i for i in range(1, 501)]      # 500 positions asked for on chr1
        self.regions = write(os.path.join(self.d, "regions.tsv"), regions("chr1", self.positions))
        self.contigs = write(os.path.join(self.d, "contigs.txt"), "chr1\n")
        self.err = write(os.path.join(self.d, "err.txt"), "")
        self.counts = os.path.join(self.d, "counts.tsv")

    def tearDown(self):
        self.tmp.cleanup()

    def check(self, result, contigs=None, err=None, status=0, min_span=None, name="chr1.vcf.gz"):
        cmd = [SCRIPT, "--file", name, "--regions", self.regions, "--contigs", contigs or self.contigs,
               "--result", result, "--stderr", err or self.err, "--status", str(status),
               "--counts", self.counts, "--attempt", "1"]
        if min_span is not None:
            cmd += ["--min-span", str(min_span)]
        return subprocess.run(cmd, capture_output=True, text=True)

    def counts_rows(self):
        with open(self.counts) as f:
            lines = [line.rstrip("\n").split("\t") for line in f]
        return [dict(zip(lines[0], line)) for line in lines[1:]]

    def test_complete_result_passes(self):
        result = write(os.path.join(self.d, "full.tsv"), rows("chr1", self.positions))
        done = self.check(result)
        self.assertEqual(done.returncode, 0, done.stderr)
        row = self.counts_rows()[0]
        self.assertEqual((row["status"], row["regions_requested"], row["positions_returned"]), ("ok", "500", "500"))

    def test_complete_result_with_missing_frequencies_passes(self):
        # most positions have no record in the frequency file, but they are spread over the whole contig
        kept = self.positions[::5] + self.positions[-1:]
        result = write(os.path.join(self.d, "sparse.tsv"), rows("chr1", kept))
        self.assertEqual(self.check(result).returncode, 0)

    def test_truncated_result_fails(self):
        # the real signature: the read died inside the first 2% of the chromosome but exited 0
        result = write(os.path.join(self.d, "short.tsv"), rows("chr1", self.positions[:74]))
        done = self.check(result)
        self.assertEqual(done.returncode, 1)
        self.assertIn("stops early", done.stderr)
        row = self.counts_rows()[0]
        self.assertEqual((row["status"], row["positions_returned"]), ("failed", "74"))
        self.assertLess(float(row["min_span"]), 0.2)

    def test_empty_result_for_a_contig_the_file_has_fails(self):
        result = write(os.path.join(self.d, "none.tsv"), "")
        done = self.check(result)
        self.assertEqual(done.returncode, 1)
        self.assertIn("returned nothing", done.stderr)

    def test_contig_absent_from_the_file_is_not_truncation(self):
        other = write(os.path.join(self.d, "chr2.txt"), "chr2\n")
        result = write(os.path.join(self.d, "none.tsv"), "")
        done = self.check(result, contigs=other, name="chr2.vcf.gz")
        self.assertEqual(done.returncode, 0, done.stderr)
        row = self.counts_rows()[0]
        self.assertEqual((row["status"], row["regions_requested"]), ("no_regions", "0"))

    def test_one_contig_of_several_returning_nothing_fails(self):
        both = write(os.path.join(self.d, "both.txt"), "chr1\nchr2\n")
        asked = write(os.path.join(self.d, "two.tsv"),
                      regions("chr1", self.positions) + regions("chr2", self.positions))
        result = write(os.path.join(self.d, "one.tsv"), rows("chr1", self.positions))
        done = subprocess.run([SCRIPT, "--file", "all.vcf.gz", "--regions", asked, "--contigs", both,
                               "--result", result, "--stderr", self.err, "--counts", self.counts],
                              capture_output=True, text=True)
        self.assertEqual(done.returncode, 1)
        self.assertIn("chr2", done.stderr + self.counts_rows()[0]["reason"])

    def test_read_error_on_stderr_fails_although_the_query_exited_0(self):
        result = write(os.path.join(self.d, "full.tsv"), rows("chr1", self.positions))
        err = write(os.path.join(self.d, "err2.txt"), "[E::bcf_sr_regions_init] BCF read error\n")
        done = self.check(result, err=err, status=0)
        self.assertEqual(done.returncode, 1)
        self.assertIn("read error", done.stderr)
        self.assertEqual(self.counts_rows()[0]["status"], "failed")

    def test_harmless_warnings_on_stderr_pass(self):
        result = write(os.path.join(self.d, "full.tsv"), rows("chr1", self.positions))
        err = write(os.path.join(self.d, "warn.txt"),
                    "[W::vcf_parse] INFO 'AC_Hom_AFR' is not defined in the header\n")
        self.assertEqual(self.check(result, err=err).returncode, 0)

    def test_nonzero_exit_fails(self):
        result = write(os.path.join(self.d, "full.tsv"), rows("chr1", self.positions))
        done = self.check(result, status=2)
        self.assertEqual(done.returncode, 1)
        self.assertIn("exited 2", done.stderr)

    def test_min_span_zero_allows_a_partial_file(self):
        # frequency files that genuinely cover part of a contig (--af_vcfs): the span check can be turned off
        result = write(os.path.join(self.d, "short.tsv"), rows("chr1", self.positions[:74]))
        self.assertEqual(self.check(result, min_span=0).returncode, 0)

    def test_counts_rows_accumulate_with_one_header(self):
        full = write(os.path.join(self.d, "full.tsv"), rows("chr1", self.positions))
        self.check(full)
        self.check(full, name="second.vcf.gz")
        with open(self.counts) as f:
            lines = f.read().splitlines()
        self.assertEqual(len(lines), 3)
        self.assertTrue(lines[0].startswith("file\t"))
        self.assertEqual([line.split("\t")[0] for line in lines[1:]], ["chr1.vcf.gz", "second.vcf.gz"])

    def test_without_regions_only_the_read_itself_is_checked(self):
        """donor_snvs: no regions were asked for, so only the exit status, the stderr and --min-rows decide"""
        result = write(os.path.join(self.d, "snvs.tsv"), rows("chr1", self.positions[:3]))
        done = subprocess.run([SCRIPT, "--file", "hprc.vcf.gz", "--result", result, "--stderr", self.err,
                               "--min-rows", "1", "--counts", self.counts], capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertEqual(self.counts_rows()[0]["status"], "no_regions")

    def test_without_regions_an_empty_result_fails_min_rows(self):
        result = write(os.path.join(self.d, "snvs.tsv"), "")
        done = subprocess.run([SCRIPT, "--file", "hprc.vcf.gz", "--result", result, "--stderr", self.err,
                               "--min-rows", "1"], capture_output=True, text=True)
        self.assertEqual(done.returncode, 1)
        self.assertIn("fewer than the 1 expected", done.stderr)

    def test_regions_without_contigs_is_a_usage_error(self):
        result = write(os.path.join(self.d, "snvs.tsv"), rows("chr1", self.positions))
        done = subprocess.run([SCRIPT, "--file", "x", "--result", result, "--regions", self.regions],
                              capture_output=True, text=True)
        self.assertEqual(done.returncode, 2)


if __name__ == "__main__":
    unittest.main()
