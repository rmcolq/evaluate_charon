"""Tests of the paper-scores-pipeline additions: Charon's scores table and uncalled reason (charon_scores.py), the
uncalled reads' strata and table (uncalled.py), the preset-strata BLAST sample (pool_blast_queries.py), the annotation
class (annotation_class.py) and the donor-distinguishing sites (donor_sites.py).

    python -m unittest discover -s tests
"""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")
sys.path.insert(0, BIN)
import annotation_class  # noqa: E402
import charon_scores  # noqa: E402
import donor_sites  # noqa: E402
import evaluate  # noqa: E402
import pool_blast_queries  # noqa: E402

REF_BED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources", "T2T_ref.bed")
CHR1 = "NC_060925.1"
FUNGUS = "NC_001133.9"


def write(path, text):
    with open(path, "w") as f:
        f.write(text)
    return path


def read_table(prefix):
    if os.path.exists(prefix + ".parquet"):
        return pd.read_parquet(prefix + ".parquet")
    return pd.read_csv(prefix + ".csv.gz")


# A Charon report: status, read id, call, length, num_hashes, mean quality, confidence, compression, details
REPORT = "".join([
    "C\thost\thuman\t500\t10\t20\t30\t0.4\thuman:9:0.9:0.9:1 microbial:1:0.1:0.1:0.01 \n",
    "C\tbug\tmicrobial\t500\t10\t20\t30\t0.4\thuman:1:0.1:0.1:0.01 microbial:9:0.9:0.9:1 \n",
    # guard: low complexity and few microbial-unique k-mers
    "U\tguarded\t\t500\t10\t20\t12\t0.2\thuman:1:0.3:0.05:0.1 microbial:5:0.7:0.1:0.9 \n",
    # low complexity but many microbial-unique k-mers: the guard would not stop it, so low confidence
    "U\tlowconf\t\t500\t10\t20\t1\t0.2\thuman:4:0.5:0.2:0.5 microbial:4:0.5:0.5:0.5 \n",
    # complex, uncalled: low confidence; fails the evaluation filter (Q5)
    "U\tlowq\t\t500\t10\t5\t3\t0.5\thuman:4:0.5:0.2:0.5 microbial:4:0.5:0.1:0.5 \n",
    "F\tshort\t\t100\t0\t5\t0\tNA\tfilter:too_short\n",
])
QUALS = ("read_id\tlength\tmean_q\nhost\t500\t20\nbug\t500\t20\nguarded\t500\t20\nlowconf\t500\t20\n"
         "lowq\t500\t5\nshort\t100\t5\n")


class GuardAndBands(unittest.TestCase):
    def test_thresholds(self):
        self.assertEqual(charon_scores.guard_thresholds(""), (0.25, 0.3))
        self.assertEqual(charon_scores.guard_thresholds("", paired=True), (0.3, 0.3))
        self.assertEqual(charon_scores.guard_thresholds("--confidence 10 --low_complexity_compression 0.2"), (0.2, 0.3))
        self.assertEqual(charon_scores.guard_thresholds("--low_complexity_unique_prop=0.4"), (0.25, 0.4))
        self.assertEqual(charon_scores.guard_thresholds("--low_complexity_compression 0.2", compression=0.1), (0.1, 0.3))

    def test_bands(self):
        s = pd.Series([0, 1.9, 2, 6.99, 7, 50, np.nan])
        self.assertEqual(charon_scores.confidence_band(s, "2,4,7").tolist(),
                         ["conf0-2", "conf0-2", "conf2-4", "conf4-7", "conf7+", "conf7+", None])
        self.assertEqual(charon_scores.confidence_bands("7,2"), ["conf0-2", "conf2-7", "conf7+"])
        self.assertEqual(len(charon_scores.uncalled_strata("2,4,7")), 8)

    def test_reason(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, df = evaluate.load_output(write(os.path.join(tmp, "r.out"), REPORT), "charon")
        reason = charon_scores.uncalled_reason(df, 0.25, 0.3)
        self.assertEqual(dict(zip(df["read_id"], reason)),
                         {"host": None, "bug": None, "guarded": "guard", "lowconf": "low_confidence",
                          "lowq": "low_confidence", "short": None})
        # no guard (compression threshold 0, as before Charon v1.2.0)
        self.assertNotIn("guard", charon_scores.uncalled_reason(df, 0, 0.3).tolist())

    def test_host_only_has_no_guard(self):
        report = "C\th\thuman\t250\t12\t19\t30\t0.4\thuman:9:0.9:0.9:1 \nU\tr\t\t250\t12\t19\t5\t0.1\thuman:4:0.3:0.01:1 \n"
        with tempfile.TemporaryDirectory() as tmp:
            _, df = evaluate.load_output(write(os.path.join(tmp, "r.out"), report), "charon_host_only")
        self.assertEqual(charon_scores.uncalled_reason(df, 0.25, 0.3).tolist(), [None, "low_confidence"])


class ScoresTable(unittest.TestCase):
    def test_every_read_with_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            files = {n: write(os.path.join(tmp, n), t) for n, t in [
                ("report.out", REPORT), ("micro.sam", ""), ("host.sam", ""), ("sampled.txt", ""),
                ("blast.txt", ""), ("quals.tsv", QUALS)]}
            subprocess.run([sys.executable, os.path.join(BIN, "evaluate.py"), "-i", files["report.out"],
                            "--microbial_sam", files["micro.sam"], "--host_sam", files["host.sam"],
                            "--host_sampled_ids", files["sampled.txt"], "--blast_result", files["blast.txt"],
                            "--classifier", "charon", "--sample_id", "s", "--ref_bed", REF_BED,
                            "--read_quals", files["quals.tsv"], "--guard_compression", "0.25",
                            "--guard_unique_prop", "0.3", "-p", "s_charon"],
                           cwd=tmp, check=True, capture_output=True)
            scores = read_table(os.path.join(tmp, "s_charon_scores")).set_index("read_id")
            summary = pd.read_csv(os.path.join(tmp, "s_charon_summary.csv")).iloc[0]
        self.assertEqual(len(scores), 6)
        self.assertEqual(scores.loc["guarded", "uncalled_reason"], "guard")
        self.assertEqual(scores.loc["lowconf", "uncalled_reason"], "low_confidence")
        self.assertTrue(pd.isna(scores.loc["bug", "uncalled_reason"]))
        self.assertEqual(scores.loc["bug", "call"], "microbial")
        self.assertEqual(scores.loc["short", "call"], "filtered")
        self.assertEqual(scores.loc["lowconf", "call"], "unclassified")
        self.assertEqual(scores.loc["guarded", "confidence_band"], "conf7+")
        self.assertAlmostEqual(float(scores.loc["guarded", "microbial_unique_prop"]), 0.1, places=5)
        for column in ["p_human", "p_microbial", "human_prop", "microbial_unique_prop", "confidence", "compression",
                       "status", "sample_id", "classifier", "passes_filter", "read_mean_q"]:
            self.assertIn(column, scores.columns)
        self.assertFalse(scores.loc["lowq", "passes_filter"])
        self.assertEqual(summary["charon_guard_compression"], 0.25)
        self.assertEqual(summary["num_uncalled_guard_charon"], 1)
        self.assertEqual(summary["num_uncalled_low_confidence_charon"], 2)

    def test_not_for_other_methods(self):
        report = "read_id\tclassification\nr1\tmicrobial\nr2\thuman\n"
        with tempfile.TemporaryDirectory() as tmp:
            files = {n: write(os.path.join(tmp, n), t) for n, t in [
                ("r.out", report), ("m.sam", ""), ("h.sam", ""), ("b.txt", "")]}
            subprocess.run([sys.executable, os.path.join(BIN, "evaluate.py"), "-i", files["r.out"],
                            "--microbial_sam", files["m.sam"], "--host_sam", files["h.sam"],
                            "--blast_result", files["b.txt"], "--classifier", "deacon", "--sample_id", "s",
                            "--ref_bed", REF_BED, "-p", "s_deacon"], cwd=tmp, check=True, capture_output=True)
            self.assertFalse([f for f in os.listdir(tmp) if "_scores" in f])


class Uncalled(unittest.TestCase):
    SAM = (f"@SQ\tSN:{CHR1}\tLN:248387328\n@SQ\tSN:{FUNGUS}\tLN:230218\n"
           f"guarded\t0\t{CHR1}\t1000\t60\t500M\t*\t0\t0\t*\t*\tNM:i:5\tAS:i:900\n"
           f"lowconf\t0\t{FUNGUS}\t100\t60\t500M\t*\t0\t0\t*\t*\tNM:i:5\tAS:i:900\n")

    def common(self, tmp):
        return {n: write(os.path.join(tmp, n), t) for n, t in [
            ("r.out", REPORT), ("q.tsv", QUALS), ("u.sam", self.SAM),
            ("b.txt", "sampled\tguarded\tconf7+_guard\nsearched\tguarded\n")]}

    def test_strata(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = self.common(tmp)
            out = os.path.join(tmp, "s.charon_uncalled.strata.tsv")
            subprocess.run([sys.executable, os.path.join(BIN, "uncalled.py"), "strata", "--report", f["r.out"],
                            "--classifier", "charon", "--read_quals", f["q.tsv"], "--out", out],
                           check=True, capture_output=True)
            strata = pd.read_csv(out, sep="\t", header=None, names=["read_id", "stratum"])
        # lowq fails the filter, so it is not in the sample's population
        self.assertEqual(dict(zip(strata["read_id"], strata["stratum"])),
                         {"guarded": "conf7+_guard", "lowconf": "conf0-2_low_confidence"})

    def test_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = self.common(tmp)
            prefix = os.path.join(tmp, "s_charon_uncalled")
            subprocess.run([sys.executable, os.path.join(BIN, "uncalled.py"), "table", "--sample", "s",
                            "--classifier", "charon", "--report", f["r.out"], "--sam", f["u.sam"],
                            "--blast_result", f["b.txt"], "--read_quals", f["q.tsv"], "--ref_bed", REF_BED,
                            "--blast_nonhuman", "--prefix", prefix], check=True, capture_output=True)
            df = read_table(prefix).set_index("read_id")
            strata = pd.read_csv(prefix + "_strata.csv").set_index("stratum")
        self.assertEqual(sorted(df.index), ["guarded", "lowconf", "lowq"])
        self.assertEqual(df.loc["guarded", "map_state"], "human_good")
        self.assertEqual(df.loc["lowconf", "map_state"], "non_human")
        self.assertEqual(df.loc["lowq", "map_state"], "unmapped")
        self.assertTrue(df.loc["guarded", "blast_sampled"])
        self.assertEqual(df.loc["guarded", "blast_stratum"], "conf7+_guard")
        self.assertEqual(df.loc["guarded", "uncalled_stratum"], "conf7+_guard")
        self.assertTrue(pd.isna(df.loc["lowq", "uncalled_stratum"]))
        self.assertEqual(df.loc["guarded", "human_aln_end"], 1499)
        for column in ["blast_human_pass", "blast_human_specific", "passes_filter", "p_microbial", "uncalled_reason",
                       "annot_class", "nonhuman_aln_ref"]:
            self.assertIn(column, df.columns)
        self.assertEqual(strata.loc["conf7+_guard", "n_uncalled"], 1)
        self.assertEqual(strata.loc["conf7+_guard", "n_reads"], 1)
        self.assertEqual(strata.loc["conf7+_guard", "n_sampled"], 1)
        self.assertEqual(strata.loc["conf7+_guard", "n_searched"], 1)
        # a non-human-only read is not in the BLAST population
        self.assertEqual(strata.loc["conf0-2_low_confidence", "n_uncalled"], 1)
        self.assertEqual(strata.loc["conf0-2_low_confidence", "n_reads"], 0)
        self.assertEqual(len(strata), 8)


class PresetStrata(unittest.TestCase):
    class Args:
        min_qual, min_length, per_stratum, max_reads, seed, preset_per_stratum = 7, 140, 0, 0, "11", 2

    def test_only_a_sample_per_preset_stratum(self):
        ids = [f"r{i}" for i in range(10)]
        preset = {f"r{i}": ("a" if i < 6 else "b") for i in range(9)}  # r9 not in the table: never searched
        quals = {i: (500, 20.0) for i in ids}
        chosen, reason, sizes = pool_blast_queries.select("S", "charon_uncalled", ids, quals, self.Args, preset)
        self.assertEqual(sizes, {"a": (6, 2), "b": (3, 2)})
        self.assertEqual(len(chosen), 4)
        self.assertNotIn("r9", chosen)
        self.assertTrue(all(reason[r].startswith("sampled:") for r in chosen))
        # the same reads whatever the order
        again, _, _ = pool_blast_queries.select("S", "charon_uncalled", ids[::-1], quals, self.Args, preset)
        self.assertEqual(sorted(chosen), sorted(again))

    def test_without_preset_unchanged(self):
        ids = ["r1", "r2"]
        chosen, reason, _ = pool_blast_queries.select("S", "charon", ids, {"r1": (500, 20.0), "r2": (500, 20.0)},
                                                      self.Args)
        self.assertEqual(chosen, ids)
        self.assertEqual(set(reason.values()), {"pass"})

    def test_load(self):
        with tempfile.TemporaryDirectory() as tmp:
            write(os.path.join(tmp, "S.1.charon_uncalled.strata.tsv"), "r1/1\tconf0-2_guard\n")
            presets = pool_blast_queries.load_preset_strata(tmp)
        self.assertEqual(presets, {("S.1", "charon_uncalled"): {"r1": "conf0-2_guard"}})


class Annotation(unittest.TestCase):
    RM_OUT = ("   SW  perc perc perc  query      position in query           matching       repeat\n"
              "score  div. del. ins.  sequence    begin     end    (left)    repeat         class/family\n\n"
              "  100  1.0  0.0  0.0  chr1        101      200 (1000) +  (CA)n          Simple_repeat\n"
              "  100  1.0  0.0  0.0  chr1        151      400 (1000) +  L1HS           LINE/L1\n"
              f"  100  1.0  0.0  0.0  {CHR1}     1001     1100 (1000) +  ALR/Alpha      Satellite/centr\n"
              "  100  1.0  0.0  0.0  chrUn_x     1        100 (1000) +  L1HS           LINE/L1\n")
    CENSAT = "chr1\t350\t500\thsat1A_1\t0\t.\n"

    def prepare(self, tmp):
        out, bg = os.path.join(tmp, "c.tsv.gz"), os.path.join(tmp, "bg.tsv")
        subprocess.run([sys.executable, os.path.join(BIN, "annotation_class.py"), "prepare",
                        "--repeatmasker", write(os.path.join(tmp, "rm.out"), self.RM_OUT),
                        "--censat", write(os.path.join(tmp, "censat.bed"), self.CENSAT), "--ref_bed", REF_BED,
                        "--out", out, "--background", bg], check=True, capture_output=True)
        return out, pd.read_csv(bg, sep="\t").set_index("class")

    def test_prepare_priority_and_background(self):
        with tempfile.TemporaryDirectory() as tmp:
            out, bg = self.prepare(tmp)
            classes = pd.read_csv(out, sep="\t")
        # satellite 350-500 and 1000-1100; simple 100-200; LINE 150-400 less both: 200-350
        self.assertEqual(int(bg.loc["satellite", "bases"]), 250)
        self.assertEqual(int(bg.loc["simple_repeat", "bases"]), 100)
        self.assertEqual(int(bg.loc["other_repeat", "bases"]), 150)
        self.assertAlmostEqual(bg["fraction"].sum(), 1.0)
        self.assertEqual(set(classes["chrom"]), {"chr1"})  # the accession is read as chr1; chrUn_x is dropped

    def test_annotate(self):
        with tempfile.TemporaryDirectory() as tmp:
            out, _ = self.prepare(tmp)
            classes = annotation_class.load_classes(out)
        df = pd.DataFrame({"human_aln_ref_name": ["chr1", "chr1", "chr1", "chr2", None],
                           "human_aln_pos": [101, 301, 5001, 1, np.nan],     # 1-based
                           "human_aln_end": [200, 500, 6000, 100, np.nan]})  # inclusive
        df = annotation_class.annotate(df, classes)
        self.assertEqual(df["annot_class"].tolist()[:4], ["simple_repeat", "satellite", "unique", "unique"])
        self.assertIsNone(df["annot_class"].iloc[4])
        self.assertAlmostEqual(df["annot_simple_repeat_prop"].iloc[0], 1.0)
        self.assertAlmostEqual(df["annot_other_repeat_prop"].iloc[1], 0.25)   # 300-350 of 300-500
        self.assertAlmostEqual(df["annot_satellite_prop"].iloc[1], 0.75)
        self.assertTrue(np.isnan(df["annot_satellite_prop"].iloc[4]))

    def test_without_annotation(self):
        df = annotation_class.annotate(pd.DataFrame({"human_aln_ref_name": ["chr1"], "human_aln_pos": [1],
                                                     "human_aln_end": [10]}), None)
        self.assertIsNone(df["annot_class"].iloc[0])


class DonorSites(unittest.TestCase):
    def test_cs(self):
        matched, subs = donor_sites.parse_cs(":3*ag:2+tt:1-c:4", 99)
        self.assertEqual(matched, [(0, 3), (4, 6), (8, 9), (9, 13)])
        self.assertEqual(subs, [(3, 102, "A", "G")])

    def sams(self, tmp, strand=0):
        # a 20 bp read; against T2T it has substitutions at read bases 5 (donor variant) and 12 (error); the donor
        # (hap2) matches at 5 and differs at 12; hap1 aligns worse (lower AS)
        t2t = (f"@SQ\tSN:{CHR1}\tLN:1000\n"
               f"r\t{strand}\t{CHR1}\t101\t60\t2S18M\t*\t0\t0\t*\t*\tNM:i:2\tAS:i:20\tcs:Z::3*ag:6*ct:7\n")
        hap2 = "@SQ\tSN:h2c\tLN:1000\n" f"r\t{strand}\th2c\t51\t60\t2S18M\t*\t0\t0\t*\t*\tNM:i:1\tAS:i:30\tcs:Z::10*tc:7\n"
        hap1 = "@SQ\tSN:h1c\tLN:1000\n" f"r\t{strand}\th1c\t51\t60\t2S18M\t*\t0\t0\t*\t*\tNM:i:3\tAS:i:10\tcs:Z::18\n"
        return {n: write(os.path.join(tmp, n), t) for n, t in [("t2t.sam", t2t), ("hap1.sam", hap1), ("hap2.sam", hap2)]}

    def test_sites(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = self.sams(tmp)
            df = donor_sites.site_table("S", {"t2t": f["t2t.sam"]}, {"hap1": f["hap1.sam"], "hap2": f["hap2.sam"]},
                                        evaluate.load_ref_bed(REF_BED))
        row = df.iloc[0]
        self.assertEqual(row["donor_hap"], "hap2")
        self.assertEqual(row["n_compared_t2t"], 18)
        self.assertEqual(row["n_ref_diff_t2t"], 2)
        self.assertEqual(row["n_donor_sites_t2t"], 1)
        self.assertEqual(row["donor_sites_t2t"], "chr1:104:A>G")
        self.assertEqual(row["t2t_aln"], "chr1:101")

    def test_reverse_strand_same_frame(self):
        # both alignments on the reverse strand: the read positions still line up
        with tempfile.TemporaryDirectory() as tmp:
            f = self.sams(tmp, strand=16)
            df = donor_sites.site_table("S", {"t2t": f["t2t.sam"]}, {"hap1": f["hap1.sam"], "hap2": f["hap2.sam"]})
        self.assertEqual(df.iloc[0]["n_donor_sites_t2t"], 1)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = self.sams(tmp)
            kept = write(os.path.join(tmp, "kept.tsv"), "r\tdeacon\nr\tnohuman\nq\tcharon\n")
            quals = write(os.path.join(tmp, "q.tsv"), "read_id\tlength\tmean_q\nr\t20\t12\nq\t500\t20\n")
            out = os.path.join(tmp, "S_donor_sites")
            subprocess.run([sys.executable, os.path.join(BIN, "donor_sites.py"), "--sample", "S",
                            "--t2t_sam", f["t2t.sam"], "--hap1_sam", f["hap1.sam"], "--hap2_sam", f["hap2.sam"],
                            "--grch38_sam", f["t2t.sam"], "--kept_by", kept, "--read_quals", quals,
                            "--ref_bed", REF_BED, "--out", out], check=True, capture_output=True)
            df = read_table(out).set_index("read_id")
        self.assertEqual(df.loc["r", "kept_by"], "deacon,nohuman")
        self.assertEqual(df.loc["r", "n_donor_sites_t2t"], 1)
        self.assertEqual(df.loc["r", "n_donor_sites_grch38"], 1)
        self.assertEqual(df.loc["q", "n_donor_sites_t2t"], 0)  # not aligned
        self.assertFalse(df.loc["r", "passes_filter"])  # 20 bp


if __name__ == "__main__":
    unittest.main()
