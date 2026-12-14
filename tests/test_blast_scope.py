"""Tests of the BLAST scope: bin/blast_scope.py, the read selection of bin/pool_blast_queries.py, the "sampled" lines of
bin/split_blast_results.py and the mean quality of bin/read_qualities.py. Run from the repository root with

    python -m unittest discover -s tests
"""
import gzip
import math
import os
import subprocess
import sys
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")
sys.path.insert(0, BIN)
import blast_scope  # noqa: E402


def write(path, text):
    with open(path, "w") as f:
        f.write(text)
    return path


class Strata(unittest.TestCase):
    def test_default_bands(self):
        self.assertEqual(blast_scope.strata(7, 140), [
            "q0-4_len0-70", "q0-4_len70-140", "q0-4_len140+", "q4-7_len0-70", "q4-7_len70-140", "q4-7_len140+",
            "q7+_len0-70", "q7+_len70-140"])

    def test_stratum_of_a_read(self):
        self.assertIsNone(blast_scope.stratum(7.0, 140, 7, 140))  # passes: the cutoffs are inclusive
        self.assertEqual(blast_scope.stratum(6.99, 140, 7, 140), "q4-7_len140+")
        self.assertEqual(blast_scope.stratum(20, 139, 7, 140), "q7+_len70-140")
        self.assertEqual(blast_scope.stratum(3.9, 69, 7, 140), "q0-4_len0-70")
        self.assertEqual(blast_scope.stratum(None, 0, 7, 140), "q0-4_len0-70")  # no quality: lowest band

    def test_other_cutoffs(self):
        self.assertEqual(blast_scope.strata(10, 50), ["q0-4_len0-50", "q0-4_len50+", "q4-10_len0-50", "q4-10_len50+",
                                                      "q10+_len0-50"])
        self.assertEqual(blast_scope.strata(7, 0), ["q0-4_len0+", "q4-7_len0+"])

    def test_sample_is_seeded_and_independent_of_order(self):
        ids = {f"r{i}" for i in range(100)}
        a = blast_scope.stratified_sample({"s": ids}, 10, 11, "S")["s"]
        b = blast_scope.stratified_sample({"s": set(sorted(ids, reverse=True))}, 10, 11, "S")["s"]
        c = blast_scope.stratified_sample({"s": ids}, 10, 12, "S")["s"]
        self.assertEqual(a, b)
        self.assertEqual(len(a), 10)
        self.assertNotEqual(a, c)
        # a smaller population that holds the sampled reads keeps them (so methods share the sample)
        sub = (ids - a) - set(sorted(ids - a)[:50]) | a
        self.assertEqual(blast_scope.stratified_sample({"s": sub}, 10, 11, "S")["s"], a)


class MeanQuality(unittest.TestCase):
    def test_phred_of_mean_error_probability(self):
        # qualities 10 and 30: error 0.1 and 0.001, mean 0.0505 -> Q12.97 (the mean of the Phred scores would be 20)
        with tempfile.TemporaryDirectory() as tmp:
            fq = write(os.path.join(tmp, "r.fq"), "@r\nAC\n+\n" + chr(33 + 10) + chr(33 + 30) + "\n")
            out = os.path.join(tmp, "q.tsv.gz")
            subprocess.run([sys.executable, os.path.join(BIN, "read_qualities.py"), "-o", out, fq], check=True,
                           capture_output=True)
            with gzip.open(out, "rt") as f:
                rows = [line.rstrip("\n").split("\t") for line in f]
        self.assertAlmostEqual(float(rows[1][2]), -10 * math.log10(0.0505), places=2)


class PoolSelection(unittest.TestCase):
    """Two methods of one sample: a, b share reads. Qualities and lengths come from the sample's read_quals table."""
    QUALS = {"pass1": (200, 12), "pass2": (140, 7), "lowq": (500, 5), "short": (100, 20), "verylow": (60, 2)}

    def run_pool(self, tmp, per_stratum=0, seed=11, extra=()):
        q = os.path.join(tmp, "quals")
        os.makedirs(q, exist_ok=True)
        with gzip.open(os.path.join(q, "S.read_quals.tsv.gz"), "wt") as f:
            f.write("read_id\tlength\tmean_q\n")
            for read_id, (length, mean_q) in self.QUALS.items():
                f.write(f"{read_id}\t{length}\t{mean_q}\n")
        queries = os.path.join(tmp, "queries")
        os.makedirs(queries, exist_ok=True)
        write(os.path.join(queries, "query1"), "".join(f">{r}\nACGT\n" for r in self.QUALS))
        write(os.path.join(queries, "query2"), "".join(f">{r}\nACGT\n" for r in ["pass1", "lowq", "short"]))
        write(os.path.join(tmp, "manifest.tsv"), "S\ta\nS\tb\n")
        subprocess.run([sys.executable, os.path.join(BIN, "pool_blast_queries.py"), "--manifest", "manifest.tsv",
                        "--queries", "queries", "--chunk_reads", "100", "--read_quals", "quals", "--min_qual", "7",
                        "--min_length", "140", "--per_stratum", str(per_stratum), "--seed", str(seed), *extra],
                       cwd=tmp, check=True, capture_output=True)
        with open(os.path.join(tmp, "selected.tsv")) as f:
            selected = [tuple(line.rstrip("\n").split("\t")) for line in f]
        with open(os.path.join(tmp, "strata.tsv")) as f:
            strata = [line.rstrip("\n").split("\t") for line in f][1:]
        return selected, strata

    def test_only_passing_reads_by_default_for_every_method(self):
        with tempfile.TemporaryDirectory() as tmp:
            selected, strata = self.run_pool(tmp)
        self.assertEqual(sorted((m, r, why) for _, m, r, why in selected),
                         [("a", "pass1", "pass"), ("a", "pass2", "pass"), ("b", "pass1", "pass")])
        sizes = {(m, s): (int(n), int(k)) for _, m, s, n, k in strata}
        self.assertEqual(sizes[("a", "q4-7_len140+")], (1, 0))
        self.assertEqual(sizes[("a", "q7+_len70-140")], (1, 0))
        self.assertEqual(sizes[("a", "q0-4_len0-70")], (1, 0))
        self.assertEqual(sizes[("b", "q0-4_len0-70")], (0, 0))
        self.assertEqual(len(strata), 16)  # every stratum of every sample and method

    def test_stratified_sample_of_filtered_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            selected, strata = self.run_pool(tmp, per_stratum=1)
        got = {(m, r): why for _, m, r, why in selected}
        self.assertEqual(got[("a", "lowq")], "sampled:q4-7_len140+")
        self.assertEqual(got[("a", "short")], "sampled:q7+_len70-140")
        self.assertEqual(got[("a", "verylow")], "sampled:q0-4_len0-70")
        self.assertEqual(got[("b", "lowq")], "sampled:q4-7_len140+")
        sizes = {(m, s): (int(n), int(k)) for _, m, s, n, k in strata}
        self.assertEqual(sizes[("a", "q4-7_len140+")], (1, 1))

    def test_sample_is_reproducible(self):
        TestQuals = dict(PoolSelection.QUALS)
        TestQuals.update({f"low{i}": (300, 5) for i in range(30)})
        with tempfile.TemporaryDirectory() as tmp1, tempfile.TemporaryDirectory() as tmp2, \
                tempfile.TemporaryDirectory() as tmp3:
            self.QUALS = TestQuals
            one, _ = self.run_pool(tmp1, per_stratum=5)
            two, _ = self.run_pool(tmp2, per_stratum=5)
            other, _ = self.run_pool(tmp3, per_stratum=5, seed=12)
        self.assertEqual(one, two)
        self.assertNotEqual(one, other)
        self.assertEqual(sum(why == "sampled:q4-7_len140+" for _, m, _r, why in one if m == "a"), 5)

    def test_max_reads_caps_passing_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            selected, _ = self.run_pool(tmp, extra=("--max_reads", "1"))
        self.assertEqual(sum(m == "a" for _, m, _r, _w in selected), 1)

    def test_max_reads_cap_is_shared_by_methods(self):
        # two methods that kept the same reads get the same capped sample (one search per read)
        with tempfile.TemporaryDirectory() as tmp:
            q = os.path.join(tmp, "quals")
            os.makedirs(q)
            ids = [f"r{i}" for i in range(20)]
            with gzip.open(os.path.join(q, "S.read_quals.tsv.gz"), "wt") as f:
                f.write("read_id\tlength\tmean_q\n" + "".join(f"{r}\t300\t20\n" for r in ids))
            os.makedirs(os.path.join(tmp, "queries"))
            fasta = "".join(f">{r}\nACGT\n" for r in ids)
            write(os.path.join(tmp, "queries", "query1"), fasta)
            write(os.path.join(tmp, "queries", "query2"), "".join(f">{r}\nACGT\n" for r in reversed(ids)))
            write(os.path.join(tmp, "manifest.tsv"), "S\ta\nS\tb\n")
            subprocess.run([sys.executable, os.path.join(BIN, "pool_blast_queries.py"), "--manifest", "manifest.tsv",
                            "--queries", "queries", "--chunk_reads", "100", "--read_quals", "quals", "--max_reads", "5"],
                           cwd=tmp, check=True, capture_output=True)
            with open(os.path.join(tmp, "selected.tsv")) as f:
                rows = [line.rstrip("\n").split("\t") for line in f]
        a = sorted(r for _s, m, r, _w in rows if m == "a")
        b = sorted(r for _s, m, r, _w in rows if m == "b")
        self.assertEqual(len(a), 5)
        self.assertEqual(a, b)

    def test_pairs_are_sampled_together(self):
        with tempfile.TemporaryDirectory() as tmp:
            q = os.path.join(tmp, "quals")
            os.makedirs(q)
            with gzip.open(os.path.join(q, "S.read_quals.tsv.gz"), "wt") as f:
                f.write("read_id\tlength\tmean_q\np\t300\t5\n")
            os.makedirs(os.path.join(tmp, "queries"))
            write(os.path.join(tmp, "queries", "query"), ">p/1\nACGT\n>p/2\nACGT\n")
            write(os.path.join(tmp, "manifest.tsv"), "S\ta\n")
            subprocess.run([sys.executable, os.path.join(BIN, "pool_blast_queries.py"), "--manifest", "manifest.tsv",
                            "--queries", "queries", "--chunk_reads", "100", "--read_quals", "quals",
                            "--per_stratum", "1"], cwd=tmp, check=True, capture_output=True)
            with open(os.path.join(tmp, "selected.tsv")) as f:
                rows = [line.rstrip("\n").split("\t") for line in f]
        self.assertEqual([r[2] for r in rows], ["p/1", "p/2"])
        self.assertTrue(all(r[3] == "sampled:q4-7_len140+" for r in rows))


class SplitSampled(unittest.TestCase):
    def test_sampled_lines(self):
        with tempfile.TemporaryDirectory() as tmp:
            write(os.path.join(tmp, "map.tsv"), "chunk_0000\tq0\tS\tr1\nchunk_0000\tq1\tS\tr2\n")
            write(os.path.join(tmp, "selected.tsv"), "S\ta\tr1\tpass\nS\ta\tr2\tsampled:q4-7_len140+\n")
            write(os.path.join(tmp, "groups.tsv"), "S\ta\n")
            os.makedirs(os.path.join(tmp, "results"))
            write(os.path.join(tmp, "results", "results_chunk_0000.txt"), "")
            subprocess.run([sys.executable, os.path.join(BIN, "split_blast_results.py"), "--map", "map.tsv",
                            "--selected", "selected.tsv", "--groups", "groups.tsv", "--results_dir", "results"],
                           cwd=tmp, check=True, capture_output=True)
            with open(os.path.join(tmp, "out", "S", "blast", "S.a.results_blastn.txt")) as f:
                lines = f.read().splitlines()
        self.assertEqual(lines, ["searched\tr1", "sampled\tr2\tq4-7_len140+", "searched\tr2"])


if __name__ == "__main__":
    unittest.main()
