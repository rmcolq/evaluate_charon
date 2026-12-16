"""Tests of bin/split_blast_results.py: its output must be identical to the first version (tests/reference/), which
held every hit in memory, where no read has more than one human hit per subject. With more, the human lines are reduced
and evaluate.py's load_blast_info must give the same table apart from human_accs (that test needs pandas and numpy and is
skipped without them). Run from the repository root with

    python -m unittest discover -s tests
"""
import os
import random
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
NEW = os.path.join(HERE, "..", "bin", "split_blast_results.py")
OLD = os.path.join(HERE, "reference", "split_blast_results_v1.py")
sys.path.insert(0, os.path.join(HERE, "..", "bin"))


def human_line(qid, sacc, pident, bitscore, start=1):
    """A line of the human genome search: "human", then qseqid sacc sscinames staxids sstart send evalue pident length
    bitscore qcovs."""
    return "\t".join(["human", qid, sacc, "Homo sapiens", "9606", str(start), str(start + 99), "1e-30", str(pident), "100",
                      str(bitscore), "90"])

# chunk, q<N>, sample, read id (a read id with an odd character, and the same read id in two samples)
MAP = [
    ("chunk_0000", "q0", "S1", "r1"), ("chunk_0000", "q1", "S1", "r2"), ("chunk_0000", "q2", "S2", "r1"),
    ("chunk_0001", "q3", "S2", "r/3"), ("chunk_0001", "q4", "S1", "r4"), ("chunk_0001", "q5", "S1", "r5"),
    ("chunk_0002", "q6", "S2", "r6"), ("chunk_0002", "q7", "S2", "r7"),  # chunk_0002 has no result file
    ("chunk_0003", "q8", "S1", "r8"), ("chunk_0003", "q9", "S1", "r9"),
]
RESULTS = {
    "chunk_0000": ["all\tq0\tNC_1\t99.0\t100", "nonhuman\tq0\tNC_2\t80.0\t50", "all\tq2\tNC_3\t90.0\t60", "all\tq0\tNC_4\t70.0\t40"],
    "chunk_0001": ["failed\tq4", human_line("q3", "NC_5", 95.0, 80), "all\tq5\tNC_6\t60.0\t30"],
    "chunk_0003": ["all\tq9\tNC_7\t88.0\t70"],  # q8 searched, no hits
}
# sample, method, read id; r10 was never searched; r5 of S1 and r9 are in several methods; one group has no reads
SELECTED = [
    ("S1", "a", "r1"), ("S1", "a", "r2"), ("S1", "b", "r1"), ("S1", "a", "r4"), ("S1", "a", "r5"), ("S1", "b", "r5"),
    ("S1", "a", "r8"), ("S1", "a", "r9"), ("S1", "a", "r10"), ("S2", "a", "r1"), ("S2", "a", "r/3"),
    ("S2", "a", "r6"), ("S2", "b", "r7"), ("S2", "b", "r1"), ("S1", "zz", "r1"),  # zz is not in groups.tsv
]
GROUPS = [("S1", "a"), ("S1", "b"), ("S2", "a"), ("S2", "b"), ("S2", "c")]


def write_tsv(path, rows):
    with open(path, "w") as out:
        out.write("".join("\t".join(row) + "\n" for row in rows))


def safe(read_id):
    return "".join(c if c.isalnum() or c in "._-" else "_" for c in read_id)


def tree(root):
    found = {}
    for folder, _, names in os.walk(root):
        for name in names:
            path = os.path.join(folder, name)
            with open(path) as handle:
                found[os.path.relpath(path, root)] = handle.read()
    return found


class SplitBlastResultsTest(unittest.TestCase):

    def run_script(self, script, work, cache, results=RESULTS, map_rows=MAP, selected=SELECTED, groups=GROUPS, old_cache=None):
        os.makedirs(work)
        write_tsv(os.path.join(work, "map.tsv"), map_rows)
        write_tsv(os.path.join(work, "selected.tsv"), selected)
        write_tsv(os.path.join(work, "groups.tsv"), groups)
        os.makedirs(os.path.join(work, "results"))
        for chunk, lines in results.items():
            with open(os.path.join(work, "results", f"results_{chunk}.txt"), "w") as out:
                out.write("".join(line + "\n" for line in lines))
        for sample, read_id, text in old_cache or []:
            os.makedirs(os.path.join(cache, sample), exist_ok=True)
            open(os.path.join(cache, sample, safe(read_id) + ".done"), "w").close()
            with open(os.path.join(cache, sample, safe(read_id) + ".txt"), "w") as out:
                out.write(text)
        if cache and old_cache is None:
            # an older cache: r6 (its chunk failed now) and r10 (never searched now) were searched before; r1 of S1 had hits
            # before, none now would remove them
            for sample, read_id, text in [("S2", "r6", "all\tr6\tOLD\t1\t1\n"), ("S1", "r10", None), ("S1", "r8", "stale\n")]:
                os.makedirs(os.path.join(cache, sample), exist_ok=True)
                open(os.path.join(cache, sample, safe(read_id) + ".done"), "w").close()
                if text:
                    with open(os.path.join(cache, sample, safe(read_id) + ".txt"), "w") as out:
                        out.write(text)
        cmd = [sys.executable, os.path.abspath(script), "--map", "map.tsv", "--selected", "selected.tsv", "--groups", "groups.tsv",
               "--results_dir", "results", "--cache", cache or ""]
        subprocess.run(cmd, cwd=work, check=True)

    def compare(self, use_cache):
        with tempfile.TemporaryDirectory() as tmp:
            trees = {}
            for name, script in [("old", OLD), ("new", NEW)]:
                work = os.path.join(tmp, name)
                cache = os.path.join(tmp, name + "_cache") if use_cache else ""
                self.run_script(script, work, cache)
                trees[name] = (tree(os.path.join(work, "out")), tree(cache) if use_cache else {})
            self.assertEqual(trees["old"][0], trees["new"][0])
            self.assertEqual(trees["old"][1], trees["new"][1])
            return trees["new"]

    def test_with_cache(self):
        out, cache = self.compare(True)
        self.assertEqual(len(out), 4 + 1)  # one file per group
        s1a = out[os.path.join("S1", "blast", "S1.a.results_blastn.txt")]
        self.assertIn("searched\tr1\nall\tr1\tNC_1\t99.0\t100\nnonhuman\tr1\tNC_2\t80.0\t50\nall\tr1\tNC_4\t70.0\t40\n", s1a)
        self.assertIn("failed\tr4\n", s1a)
        self.assertIn("searched\tr8\nsearched\tr9\nall\tr9\tNC_7\t88.0\t70\n", s1a)
        self.assertIn("searched\tr10\n", s1a)  # from the cache
        self.assertIn("failed\tr6\n", out[os.path.join("S2", "blast", "S2.a.results_blastn.txt")])  # chunk without results
        self.assertNotIn(os.path.join("S1", "r8.txt"), cache)  # no hits now: the old cache entry goes

    def test_without_cache(self):
        out, cache = self.compare(False)
        self.assertEqual(cache, {})
        self.assertIn("failed\tr10\n", out[os.path.join("S1", "blast", "S1.a.results_blastn.txt")])
        self.assertEqual(out[os.path.join("S2", "blast", "S2.c.results_blastn.txt")], "")

    def test_no_spool_left_behind(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.run_script(NEW, os.path.join(tmp, "w"), "")
            self.assertEqual(sorted(os.listdir(os.path.join(tmp, "w"))), ["groups.tsv", "map.tsv", "out", "results", "selected.tsv"])

    def test_chunks_not_together(self):
        with tempfile.TemporaryDirectory() as tmp:
            os.makedirs(os.path.join(tmp, "results"))
            write_tsv(os.path.join(tmp, "map.tsv"), [("c1", "q0", "S", "a"), ("c2", "q1", "S", "b"), ("c1", "q2", "S", "c")])
            write_tsv(os.path.join(tmp, "selected.tsv"), [("S", "m", "a")])
            write_tsv(os.path.join(tmp, "groups.tsv"), [("S", "m")])
            result = subprocess.run([sys.executable, NEW, "--map", "map.tsv", "--selected", "selected.tsv", "--groups", "groups.tsv",
                                     "--results_dir", "results"], cwd=tmp, capture_output=True)
            self.assertNotEqual(result.returncode, 0)

    def test_human_lines_with_and_without_read_coordinates(self):
        """New human lines carry qstart and qend (14 fields); an older cache's have 12. Both are accepted and reduced."""
        new_line = lambda qid, bitscore, qs: human_line(qid, "chr1", 99.0, bitscore) + f"\t{qs}\t{qs + 99}"
        lines = [new_line("q0", 100, 1), new_line("q0", 150, 5), new_line("q0", 120, 9)]
        old_cache = [("S1", "r1", human_line("r1", "chr2", 95.0, 80) + "\n")]
        with tempfile.TemporaryDirectory() as tmp:
            work = os.path.join(tmp, "w")
            self.run_script(NEW, work, os.path.join(tmp, "cache"), results={"chunk_0000": lines},
                            map_rows=[("chunk_0000", "q0", "S1", "r0")], selected=[("S1", "a", "r0"), ("S1", "a", "r1")],
                            groups=[("S1", "a")], old_cache=old_cache)
            with open(os.path.join(work, "out", "S1", "blast", "S1.a.results_blastn.txt")) as handle:
                out = handle.read().splitlines()
        r0 = [l.split("\t") for l in out if l.startswith("human\tr0\t")]
        # the first line with the best identity (all tie at 99) and the line with the best bitscore, whole
        self.assertEqual([(f[10], f[12], len(f)) for f in r0], [("100", "1", 14), ("150", "5", 14)])
        r1 = [l.split("\t") for l in out if l.startswith("human\tr1\t")]
        self.assertEqual([len(f) for f in r1], [12])

    def test_human_hits_reduced(self):
        """Many human hits per read and subject (ties included), mixed with non-human ones, in a new search and in an
        older cache: the new output is far smaller and evaluate.py reads the same table from it, apart from human_accs."""
        rng = random.Random(1)
        reads = [f"r{i}" for i in range(6)]
        map_rows = [("chunk_0000", f"q{i}", "S1", r) for i, r in enumerate(reads[:5])]
        lines = []
        for _ in range(3000):
            i = rng.randrange(5)
            if rng.random() < 0.1:
                lines.append("\t".join(["nonhuman", f"q{i}", f"NC_{rng.randrange(9)}", "Pan troglodytes", "9598", "1", "100",
                                        "1e-20", str(rng.choice([85.0, 92.5, 99.0])), "100", str(rng.randrange(50, 200)), "80"]))
            else:
                lines.append(human_line(f"q{i}", f"chr{rng.randrange(1, 4)}", rng.choice([88.0, 91.5, 95.0, 99.0]),
                                        rng.randrange(50, 200), start=rng.randrange(10 ** 6)))
        old_cache = [("S1", "r5", "".join(human_line("q", f"chr{rng.randrange(1, 3)}", rng.choice([90.0, 97.0]),
                                                     rng.randrange(50, 150), rng.randrange(10 ** 6)).replace("\tq\t", "\tr5\t") + "\n"
                                          for _ in range(400)))]
        selected = [("S1", m, r) for m in ("a", "b") for r in reads]
        groups = [("S1", "a"), ("S1", "b")]
        files = {}
        with tempfile.TemporaryDirectory() as tmp:
            for name, script in [("old", OLD), ("new", NEW)]:
                work = os.path.join(tmp, name)
                self.run_script(script, work, os.path.join(tmp, name + "_cache"), results={"chunk_0000": lines},
                                map_rows=map_rows, selected=selected, groups=groups, old_cache=old_cache)
                files[name] = os.path.join(work, "out", "S1", "blast", "S1.a.results_blastn.txt")
            with open(files["old"]) as old, open(files["new"]) as new:
                old_text, new_text = old.read(), new.read()
            self.assertLess(len(new_text), len(old_text) / 5)
            new_lines = new_text.splitlines()
            self.assertEqual([l for l in new_lines if not l.startswith("human")],
                             [l for l in old_text.splitlines() if not l.startswith("human")])
            for r in reads:  # at most two human lines per read and subject
                subjects = [l.split("\t")[2] for l in new_lines if l.startswith(f"human\t{r}\t")]
                self.assertTrue(all(subjects.count(c) <= 2 for c in set(subjects)))
            try:
                import evaluate
            except ImportError as error:
                self.skipTest(f"evaluate.py cannot be imported here: {error}")
            old_df = evaluate.load_blast_info(files["old"]).set_index("read_id").sort_index()
            new_df = evaluate.load_blast_info(files["new"]).set_index("read_id").sort_index()
            self.assertEqual(len(new_df), len(reads))
            for read_id in reads:
                self.assertTrue(set(new_df.loc[read_id, "human_accs"].split(";")) <= set(old_df.loc[read_id, "human_accs"].split(";")))
            old_df, new_df = old_df.drop(columns="human_accs"), new_df.drop(columns="human_accs")
            self.assertTrue(old_df.equals(new_df), f"\n{old_df.compare(new_df)}")


if __name__ == "__main__":
    unittest.main()
