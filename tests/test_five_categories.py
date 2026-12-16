"""Tests of analysis/five_categories.py: one test per row of the binning table of the paper plan ("Binning rule: five
categories"), then the outputs (counts, pooling, extrapolation, disagreement table, leak overlap) on made-up tables.
Run from the repository root with

    python -m unittest discover -s tests
"""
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

R = 1.1


def read(map_state="unmapped", blast=None, passes=True, sampled=False, **extra):
    """One kept read. blast: None (searched, no hit), "B0" (not searched), "failed", or a dict of hit values:
    h (human bitscore), cov, pid (human coverage and identity), n (non-human bitscore)."""
    row = {"read_id": extra.pop("read_id", "r"), "classification": "microbial", "status": "C", "map_state": map_state,
           "passes_filter": passes, "blast_sampled": sampled, "blast_searched": True, "blast_failed": False,
           "blast_nonhuman_run": True, "human_bitscore": np.nan, "human_qcov": np.nan, "human_pident": np.nan,
           "nonhuman_bitscore": np.nan, "read_length": 1000, "read_mean_q": 12.0}
    if blast == "B0":
        row["blast_searched"] = False
    elif blast == "failed":
        row["blast_searched"], row["blast_failed"] = False, True
    elif blast:
        row["human_bitscore"] = blast.get("h", np.nan)
        row["human_qcov"] = blast.get("cov", 95 if "h" in blast else np.nan)
        row["human_pident"] = blast.get("pid", 99 if "h" in blast else np.nan)
        row["nonhuman_bitscore"] = blast.get("n", np.nan)
    row.update(extra)
    return row


def categorise(*rows):
    df = pd.DataFrame(list(rows))
    return fc.assign_categories(df, min_cov=80, min_pident=90, ratio=R)


def category(**kwargs):
    out = categorise(read(**kwargs)).iloc[0]
    return out["category"], out["blast_state"], out["rule"]


class BinningTable(unittest.TestCase):
    """One test per row of the plan's table. M1 good human alignment (tier 2), M2 weak human alignment, M3 non-human
    contig, M4 unmapped, M5 both human and non-human alignments."""

    # --- M1 ---
    def test_m1_b2_b4_strong_human(self):
        self.assertEqual(category(map_state="human_good", blast={"h": 900})[:2], ("strong_human", "B2"))
        self.assertEqual(category(map_state="human_good", blast={"h": 900, "n": 500})[:2], ("strong_human", "B4"))

    def test_m1_b1_no_hit_weak_human(self):
        self.assertEqual(category(map_state="human_good")[:2], ("weak_human", "B1"))

    def test_m1_b3_below_threshold_human_hit_weak_human(self):
        self.assertEqual(category(map_state="human_good", blast={"h": 900, "cov": 40})[:2], ("weak_human", "B3"))
        self.assertEqual(category(map_state="human_good", blast={"h": 900, "pid": 80})[:2], ("weak_human", "B3"))

    def test_m1_ratio_test_fails_weak_human(self):
        # tier 3 but not tier 4: B5 with the human hit higher, or B2-like but the non-human hit too close
        cat, state, rule = category(map_state="human_good", blast={"h": 1000, "n": 950})
        self.assertEqual((cat, state, rule), ("weak_human", "B5", "M1:ratio_failed"))

    def test_m1_b6_non_human_higher_cannot_exclude(self):
        self.assertEqual(category(map_state="human_good", blast={"h": 500, "n": 900}),
                         ("cannot_exclude", "B6", "M1:non_human_higher"))
        # any non-human hit higher than the human one, not only R times higher
        self.assertEqual(category(map_state="human_good", blast={"h": 880, "n": 900})[0], "cannot_exclude")

    def test_m1_b7_non_human_only_cannot_exclude(self):
        self.assertEqual(category(map_state="human_good", blast={"n": 900}),
                         ("cannot_exclude", "B7", "M1:non_human_only"))

    def test_m1_b0_not_assessed(self):
        self.assertEqual(category(map_state="human_good", blast="B0")[:2], ("not_assessed", "B0"))
        out = categorise(read(map_state="human_good", blast="failed")).iloc[0]
        self.assertEqual((out["category"], out["not_assessed_reason"]), ("not_assessed", "blast_failed"))

    # --- M2: treated as unmapped ---
    def test_m2_weak_alignment_treated_as_unmapped(self):
        for blast, expected in ((None, "cannot_exclude"), ({"h": 900}, "strong_human"), ({"n": 900}, "strong_non_human"),
                                ({"h": 500, "n": 900}, "weak_non_human"), ({"h": 900, "cov": 40}, "cannot_exclude"),
                                ("B0", "not_assessed")):
            self.assertEqual(category(map_state="human_weak", blast=blast)[0],
                             category(map_state="unmapped", blast=blast)[0])
            self.assertEqual(category(map_state="human_weak", blast=blast)[0], expected)

    # --- M3 ---
    def test_m3_non_human_contig_strong_non_human_without_blast(self):
        self.assertEqual(category(map_state="non_human", blast="B0")[0], "strong_non_human")
        # the mapping stands even if the read happens to have a BLAST human hit
        self.assertEqual(category(map_state="non_human", blast={"h": 900})[0], "strong_non_human")

    # --- M4 ---
    def test_m4_b2_b4_passing_strong_human(self):
        self.assertEqual(category(blast={"h": 900})[:2], ("strong_human", "B2"))
        self.assertEqual(category(blast={"h": 900, "n": 500})[:2], ("strong_human", "B4"))

    def test_m4_human_stronger_failing_a_test_weak_human(self):
        # failing coverage with a lower non-human hit; failing the ratio test
        self.assertEqual(category(blast={"h": 900, "cov": 40, "n": 500})[0], "weak_human")
        self.assertEqual(category(blast={"h": 1000, "n": 950})[0], "weak_human")
        # a human hit only, but the non-human search did not run: not shown human-specific
        self.assertEqual(category(blast={"h": 900}, blast_nonhuman_run=False)[0], "weak_human")

    def test_m4_b3_below_threshold_human_only_cannot_exclude(self):
        self.assertEqual(category(blast={"h": 900, "cov": 40}),
                         ("cannot_exclude", "B3", "M4:human_below_thresholds_only"))

    def test_m4_b5_higher_bitscore_decides(self):
        self.assertEqual(category(blast={"h": 1000, "n": 960})[:2], ("weak_human", "B5"))
        self.assertEqual(category(blast={"h": 960, "n": 1000})[:2], ("weak_non_human", "B5"))
        # a tie goes to the human side (HUMAN_WINS_TIES)
        self.assertEqual(category(blast={"h": 1000, "n": 1000})[0], "weak_human")
        self.assertEqual(category(map_state="human_good", blast={"h": 1000, "n": 1000})[0], "weak_human")

    def test_m4_b6_weak_non_human(self):
        self.assertEqual(category(blast={"h": 500, "n": 900})[:2], ("weak_non_human", "B6"))
        # any human hit, even below the thresholds, keeps a read out of strong non-human
        self.assertEqual(category(blast={"h": 100, "cov": 10, "pid": 70, "n": 900})[0], "weak_non_human")

    def test_m4_b7_strong_non_human(self):
        self.assertEqual(category(blast={"n": 900})[:2], ("strong_non_human", "B7"))

    def test_m4_b1_cannot_exclude(self):
        self.assertEqual(category()[:2], ("cannot_exclude", "B1"))

    def test_m4_b0_not_assessed(self):
        out = categorise(read(blast="B0")).iloc[0]
        self.assertEqual((out["category"], out["not_assessed_reason"]), ("not_assessed", "not_searched"))

    # --- M5 ---
    def test_m5_both_binned_by_human_alignment(self):
        # good human alignment: the M1 rows, so a non-human-only BLAST result is cannot exclude, not strong non-human
        good = dict(map_state="both", human_aln_good=True)
        self.assertEqual(category(blast={"h": 900}, **good)[0], "strong_human")
        self.assertEqual(category(**good)[0], "weak_human")
        self.assertEqual(category(blast={"n": 900}, **good)[0], "cannot_exclude")
        # weak human alignment: the M4 rows
        weak = dict(map_state="both", human_aln_good=False)
        self.assertEqual(category(**weak)[0], "cannot_exclude")
        self.assertEqual(category(blast={"n": 900}, **weak)[0], "strong_non_human")
        self.assertEqual(category(blast="B0", **weak)[0], "not_assessed")

    # --- filtered reads ---
    def test_filtered_not_sampled_not_assessed(self):
        out = categorise(read(blast={"h": 900}, passes=False)).iloc[0]
        self.assertEqual((out["category"], out["not_assessed_reason"], out["category_if_searched"]),
                         ("not_assessed", "filtered", "strong_human"))

    def test_filtered_sampled_categorised(self):
        out = categorise(read(blast={"h": 900}, passes=False, sampled=True)).iloc[0]
        self.assertEqual((out["category"], out["sampled"]), ("strong_human", True))


class DerivedColumns(unittest.TestCase):
    """Tables written before the paper-blast-scope branch: map_state and the filter from the older columns."""

    def test_map_state_from_primary_alignment(self):
        df = pd.DataFrame({
            "read_id": ["u", "good", "lowq", "short", "ebv", "fungus"], "classification": "microbial",
            "unmapped": [True, False, False, False, False, False],
            "ref": [np.nan, "NC_060925.1", "NC_060925.1", "NC_060925.1", "NC_007605.1", "NC_001133.9"],
            "ref_name": ["", "chr1", "chr1", "chr1", "EBV", "non-human"],
            "mapq": [np.nan, 60, 3, 60, 60, 60], "total_aligned_prop": [np.nan, 0.9, 0.9, 0.2, 1.0, 1.0],
            "blast_searched": [True, True, True, True, False, False], "read_length": 500, "read_mean_q": 12.0})
        out = fc.assign_categories(df)
        self.assertEqual(list(out["map_state"]),
                         ["unmapped", "human_good", "human_weak", "human_weak", "non_human", "non_human"])
        self.assertEqual(list(out["category"]), ["cannot_exclude", "weak_human", "cannot_exclude", "cannot_exclude",
                                                 "strong_non_human", "strong_non_human"])

    def test_filter_from_read_quals(self):
        df = pd.DataFrame([read(read_id=i, read_mean_q=q, read_length=n) for i, q, n in
                           (("a", 7.0, 140), ("b", 6.9, 1000), ("c", 20.0, 139))]).drop(columns="passes_filter")
        out = fc.assign_categories(df, min_qual=7, min_length=140)
        self.assertEqual(list(out["passes_filter"]), [True, False, False])


class Outputs(unittest.TestCase):
    def test_counts_and_pooling(self):
        reads = categorise(read(read_id="a", blast={"h": 900}, read_length=2000),
                           read(read_id="b", read_length=1000),
                           read(read_id="c", map_state="non_human", read_length=500),
                           read(read_id="d", passes=False, read_length=100))
        den = {"n_input_reads": 1_000_000, "input_bases": 1e9, "n_input_reads_pass": 900_000, "input_bases_pass": 9e8}
        rows = pd.DataFrame(fc.count_categories(reads, "S1", "charon", den)).set_index("category")
        self.assertEqual(rows.loc["strong_human", "n_reads"], 1)
        self.assertEqual(rows.loc["strong_human", "bases_per_gb"], 2000)
        self.assertEqual(rows.loc["cannot_exclude", "per_million_reads"], 1)
        self.assertEqual(rows.loc["not_assessed_filtered", "n_reads"], 1)
        self.assertEqual(rows.loc["possible_human", "n_reads"], 2)
        self.assertEqual(rows.loc["confirmed_human", "n_reads"], 1)
        # strong non-human and not_assessed of passing reads are counted too; the filtered read is counted only once
        self.assertEqual(rows.loc[fc.CATEGORIES + ["not_assessed_filtered"], "n_reads"].sum(), 4)

        s2 = pd.DataFrame(fc.count_categories(reads, "S2", "charon", den))
        pooled = fc.pool(pd.concat([rows.reset_index(), s2])).set_index(["method", "category"])
        p = pooled.loc[("charon", "possible_human")]
        self.assertEqual((p["n_reads"], p["n_input_reads"], p["n_samples"]), (4, 2_000_000, 2))
        self.assertLess(p["per_million_lo"], 2)
        self.assertGreater(p["per_million_hi"], 2)

    def test_aligned_bases_per_gb_beside_whole_read_bases(self):
        # a: strong human, 2000 bp read with 1500 bases on human contigs; b: cannot exclude, unmapped (0), with no
        # BLAST bases; e: weak human from BLAST only (no human alignment), 800 BLAST bases
        reads = categorise(read(read_id="a", map_state="human_good", blast={"h": 900}, read_length=2000,
                                human_aligned_bases=1500, human_aligned_frac=0.75),
                           read(read_id="b", read_length=1000, human_aligned_bases=0, human_aligned_frac=0.0),
                           read(read_id="e", blast={"h": 900, "n": 850, "cov": 80}, read_length=1000,
                                human_aligned_bases=0, human_aligned_frac=0.0, blast_human_aligned_bases=800))
        den = {"n_input_reads": 1_000_000, "input_bases": 1e9, "n_input_reads_pass": 1e6, "input_bases_pass": 1e9}
        rows = pd.DataFrame(fc.count_categories(reads, "S1", "charon", den)).set_index("category")
        self.assertEqual(rows.loc["strong_human", "bases_per_gb"], 2000)
        self.assertEqual(rows.loc["strong_human", "human_aligned_bases_per_gb"], 1500)
        self.assertEqual(rows.loc["cannot_exclude", "human_aligned_bases_per_gb"], 0)
        self.assertEqual(rows.loc["weak_human", "human_aligned_bases"], 0)
        self.assertEqual(rows.loc["weak_human", "blast_human_aligned_bases_per_gb"], 800)
        self.assertEqual(rows.loc["possible_human", "human_aligned_bases"], 1500)
        pooled = fc.pool(pd.concat([rows.reset_index(), rows.reset_index().assign(sample="S2")])) \
            .set_index(["method", "category"])
        self.assertEqual(pooled.loc[("charon", "strong_human"), "human_aligned_bases_per_gb"], 1500)

    def test_aligned_bases_empty_on_older_tables(self):
        reads = categorise(read(read_id="a", blast={"h": 900}))
        den = {"n_input_reads": 1e6, "input_bases": 1e9, "n_input_reads_pass": 1e6, "input_bases_pass": 1e9}
        rows = pd.DataFrame(fc.count_categories(reads, "S1", "charon", den)).set_index("category")
        self.assertTrue(np.isnan(rows.loc["strong_human", "human_aligned_bases_per_gb"]))
        self.assertTrue(np.isnan(rows.loc["strong_human", "n_guard_escape"]))

    def test_aligned_distribution_by_category_and_tier(self):
        # four weak human reads at leak tier 2, fractions 0.05, 0.5, 0.95, 1.0; one not mapped (empty), tier 1
        rows = [read(read_id=f"r{i}", map_state="human_good", blast={"h": 900, "n": 990}, leak_tier=2,
                     human_aligned_frac=f, human_aligned_bases=f * 1000) for i, f in enumerate([0.05, 0.5, 0.95, 1.0])]
        rows.append(read(read_id="nm", map_state="", leak_tier=1))
        reads = categorise(*rows)
        frame = fc.aligned_frame(reads, "S1", "charon")
        per_sample, pooled, _, _ = fc.aligned_tables([frame, frame.assign(sample="S2")])
        t = per_sample[(per_sample["sample"] == "S1") & (per_sample["view"] == "pass")].set_index(["split", "set"])
        cx = t.loc[("category", "cannot_exclude")]   # non-human higher: cannot exclude
        self.assertEqual((cx["n_reads"], cx["n_mapped"], cx["n_frac_gt_0.9"], cx["n_frac_lt_0.1"]), (4, 4, 2, 1))
        self.assertAlmostEqual(cx["frac_median"], 0.725)
        self.assertAlmostEqual(cx["human_aligned_bases"], 2500)
        t2 = t.loc[("leak_tier", "tier2")]
        self.assertEqual((t2["n_reads"], t2["n_mapped"]), (4, 4))
        t1 = t.loc[("leak_tier", "tier1")]
        self.assertEqual((t1["n_reads"], t1["n_mapped"]), (5, 4))   # the read not mapped has no fraction
        p = pooled[(pooled["group"] == "all") & (pooled["view"] == "pass")].set_index(["split", "set"])
        self.assertEqual(p.loc[("leak_tier", "tier2"), "n_mapped"], 8)
        self.assertEqual(p.loc[("leak_tier", "tier2"), "n_samples"], 2)

    def test_guard_escape_by_category_and_annotation(self):
        # the pipeline's column where there is one; otherwise from Charon's compression and microbial_unique_prop
        reads = categorise(
            read(read_id="a", map_state="human_good", blast={"h": 900}, guard_escape=True, annot_class="satellite",
                 human_aln_ref="NC_060925.1"),
            read(read_id="b", map_state="human_good", blast={"h": 900}, guard_escape=False),
            read(read_id="c", map_state="human_good", blast={"h": 900}, guard_escape=True, annot_class=None,
                 human_aln_ref="NC_060925.1"))
        frame = fc.aligned_frame(reads, "S1", "charon")
        _, _, guard, guard_pooled = fc.aligned_tables([frame])
        g = guard[guard["view"] == "pass"].set_index(["category", "annot_class"])
        self.assertEqual(g.loc[("strong_human", "all"), "n_guard_escape"], 2)
        self.assertEqual(g.loc[("strong_human", "all"), "n_reads"], 3)
        self.assertEqual(g.loc[("strong_human", "satellite"), "n_guard_escape"], 1)
        self.assertEqual(g.loc[("strong_human", "not_annotated"), "n_guard_escape"], 1)
        self.assertEqual(guard_pooled.set_index(["view", "category", "annot_class"])
                         .loc[("all", "strong_human", "all"), "n_guard_escape"], 2)

        older = pd.DataFrame([read(read_id="x", compression=0.2, microbial_unique_prop=0.5),
                              read(read_id="y", compression=0.2, microbial_unique_prop=0.1),
                              read(read_id="z", compression=0.4, microbial_unique_prop=0.5)])
        self.assertEqual(fc.guard_escape(older).tolist(), [True, False, False])
        deacon = pd.DataFrame([read(read_id="x")])
        self.assertTrue(fc.guard_escape(deacon).isna().all())
        self.assertEqual(fc.aligned_tables([fc.aligned_frame(categorise(read()), "S1", "deacon")])[2].shape[0], 0)

    def test_combinations_count_every_rule(self):
        reads = categorise(read(read_id="a", map_state="human_good", blast={"n": 900}),
                           read(read_id="b", map_state="human_good", blast={"n": 900}),
                           read(read_id="c", map_state="both", human_aln_good=True))
        combos = pd.DataFrame(fc.combinations(reads, "S1", "charon"))
        row = combos[combos["rule"] == "M1:non_human_only"].iloc[0]
        self.assertEqual((row["map_state"], row["blast_state"], row["n_reads"]), ("human_good", "B7", 2))
        self.assertEqual(combos[combos["map_state"] == "both"]["n_reads"].sum(), 1)

    def test_filtered_extrapolation(self):
        rows = [read(read_id=f"s{i}", passes=False, sampled=True, filter_stratum="q4-7_len140+",
                     blast={"h": 900} if i < 3 else None) for i in range(4)]
        rows += [read(read_id=f"u{i}", passes=False, filter_stratum="q4-7_len140+") for i in range(4)]
        rows += [read(read_id="nh", map_state="non_human", passes=False, filter_stratum="q4-7_len140+")]
        out = pd.DataFrame(fc.extrapolate(categorise(*rows), "S1", "charon"))
        stratum = out[(out["stratum"] == "q4-7_len140+")].set_index("category")
        self.assertEqual(stratum.loc["strong_human", "stratum_size"], 8)
        self.assertEqual(stratum.loc["strong_human", "estimate"], 6)    # 3 of 4 sampled, 8 in the stratum
        self.assertEqual(stratum.loc["cannot_exclude", "estimate"], 2)
        self.assertLessEqual(stratum.loc["strong_human", "lo"], 6)
        total = out[out["stratum"] == "all"].set_index("category")
        self.assertEqual(total.loc["strong_non_human", "estimate"], 1)   # the non-human contig read, counted directly
        self.assertEqual(total.loc["strong_human", "estimate"], 6)
        self.assertEqual(total.loc["strong_human", "stratum_size"], 9)

    def test_default_stratum_named_as_the_pipeline(self):
        # bin/blast_scope.py's names with --min_eval_qual 7 --min_eval_length 140
        df = pd.DataFrame({"read_mean_q": [3.0, 5.0, 8.0, np.nan], "read_length": [50, 100, 50, 500]})
        self.assertEqual(list(fc.default_stratum(df)), ["q0-4_len0-70", "q4-7_len70-140", "q7+_len0-70",
                                                        "q0-4_len140+"])
        # filter_stratum, then blast_stratum, then the default; empty for passing reads
        df = pd.DataFrame([read(read_id="a", passes=False, filter_stratum="q4-7_len140+", blast_stratum="x"),
                           read(read_id="b", passes=False, filter_stratum=None, blast_stratum="q0-4_len0-70"),
                           read(read_id="c", passes=False, read_mean_q=5.0, read_length=1000),
                           read(read_id="d")])
        self.assertEqual(list(fc.assign_categories(df)["stratum"]), ["q4-7_len140+", "q0-4_len0-70", "q4-7_len140+", ""])

    def test_strata_table_gives_the_population(self):
        # 6 filtered reads in the stratum, but the pipeline's strata table says 4 are BLAST queries (the 2 unmapped
        # ones were not, without --blast_unmapped): the sample is scaled to 4, and 2 are reported outside it
        rows = [read(read_id=f"s{i}", map_state="human_weak", passes=False, sampled=True, filter_stratum="q0-4_len0-70",
                     blast={"h": 900} if i == 0 else None) for i in range(2)]
        rows += [read(read_id=f"w{i}", map_state="human_weak", passes=False, filter_stratum="q0-4_len0-70")
                 for i in range(2)]
        rows += [read(read_id=f"u{i}", map_state="unmapped", passes=False, blast="B0", filter_stratum="q0-4_len0-70")
                 for i in range(2)]
        reads = categorise(*rows)
        out = pd.DataFrame(fc.extrapolate(reads, "S1", "charon", {"pass": 10, "q0-4_len0-70": 4}))
        row = out[(out["stratum"] == "q0-4_len0-70") & (out["category"] == "strong_human")].iloc[0]
        self.assertEqual((row["stratum_size"], row["not_in_blast_population"], row["estimate"]), (4, 2, 2.0))
        self.assertEqual(row["population_from"], "strata_table")
        with tempfile.TemporaryDirectory() as tmp:
            os.makedirs(os.path.join(tmp, "S1"))
            pd.DataFrame({"sample_id": "S1", "classifier": "charon", "stratum": ["pass", "q0-4_len0-70"],
                          "n_reads": [10, 4], "n_sampled": [None, 2], "n_searched": [10, 2], "n_failed": [0, 0]}) \
                .to_csv(os.path.join(tmp, "S1", "S1_charon_strata.csv"), index=False)
            self.assertEqual(fc.load_strata(tmp, "S1", "charon"), {"pass": 10, "q0-4_len0-70": 4})
            self.assertIsNone(fc.load_strata(tmp, "S1", "deacon"))


def calls(ids, kept_ids, removed_ids=()):
    return pd.DataFrame({"read_id": ids, "status": "C",
                         "classification": ["microbial" if i in kept_ids else "human" if i in removed_ids else ""
                                            for i in ids]})


class Disagreements(unittest.TestCase):
    def test_one_row_per_read_where_a_method_disagrees(self):
        ids = ["h_ok", "h_leak", "m_ok", "m_removed", "m_unclassified"]
        truth = pd.DataFrame({"label": ["human", "human", "E. coli", "E. coli", "E. coli"]}, index=ids)
        truth["truth"] = np.where(truth["label"] == "human", "human", "microbial")
        curated = truth.copy()
        curated.loc["h_leak", ["label", "truth"]] = ["E. coli", "microbial"]
        calls_by = {"charon": calls(ids, {"h_leak", "m_ok", "m_unclassified"}, {"h_ok", "m_removed"}),
                    "deacon": calls(ids, {"m_ok", "m_removed", "m_unclassified"}, {"h_ok", "h_leak"})}
        calls_by["charon"].loc[4, "status"] = "U"
        calls_by["deacon"].loc[4, "status"] = "U"
        leaks = categorise(read(read_id="h_leak", map_state="human_weak", blast={"h": 500, "n": 900},
                                human_aln_ref="NC_060935.1", human_aln_ref_name="chr11", human_aln_pos=8650123,
                                human_aln_mapq=3, human_aln_length=210, human_aln_prop=0.44,
                                human_aln_identity=0.97, human_aln_type="primary", human_aln_good=False,
                                seq_length=480, nonhuman_name="Escherichia coli", nonhuman_acc="NZ_CP009072.1",
                                nonhuman_pident=99, nonhuman_qcov=95, human_hit="NC_060935.1:100-300"))
        table = fc.disagreement_table("S1", calls_by, fc.read_level({"charon": leaks}), truth, curated)
        self.assertEqual(sorted(table["read_id"]), ["h_leak", "m_removed", "m_unclassified"])
        row = table.set_index("read_id").loc["h_leak"]
        self.assertEqual((row["call_charon"], row["call_deacon"], row["disagrees_charon"], row["disagrees_deacon"]),
                         ("kept", "removed", True, False))
        self.assertEqual((row["truth"], row["truth_curated"], row["category"]),
                         ("human", "microbial", "weak_non_human"))
        self.assertEqual(row["human_aln_mapq"], 3)
        self.assertIn("human chr11:8650123 MAPQ 3, 210/480 bp (44%) aligned, 97% id, fails tier 2 [primary]",
                      row["notes"])
        self.assertIn("best human hit 500 bits, 99% id, 95% cov (NC_060935.1:100-300)", row["notes"])
        self.assertIn("Escherichia coli 900 bits, 99% id, 95% cov (NZ_CP009072.1)", row["notes"])
        self.assertEqual((row["nonhuman_acc"], row["human_aln_ref_name"]), ("NZ_CP009072.1", "chr11"))
        self.assertIn("no non-human alignment", row["notes"])
        removed = table.set_index("read_id").loc["m_removed"]
        self.assertEqual((removed["call_charon"], removed["call_deacon"]), ("removed", "kept"))
        self.assertEqual(removed["not_assessed_reason"], "no_per_read_record")

    def test_read_level_prefers_assessed_and_flags_conflicts(self):
        a = categorise(read(read_id="x", blast="B0"), read(read_id="y", blast={"h": 900}))
        b = categorise(read(read_id="x", blast={"n": 900}), read(read_id="y", blast={"n": 900}))
        reads = fc.read_level({"charon": a, "deacon": b})
        self.assertEqual(reads.loc["x", "category"], "strong_non_human")
        self.assertFalse(reads.loc["x", "category_conflict"])
        self.assertEqual(reads.loc["y", "category"], "strong_human")
        self.assertTrue(reads.loc["y", "category_conflict"])


class LeakOverlap(unittest.TestCase):
    def tables(self):
        common = dict(blast={"h": 900})
        def m(*extra):
            return categorise(read(read_id="all", **common), *extra)
        return {"charon": m(read(read_id="c_only", read_length=300, read_compression=0.2, read_gc=0.6)),
                "deacon": m(read(read_id="d_and_n")),
                "nohuman": m(read(read_id="d_and_n"), read(read_id="nh_nonhuman", blast={"n": 900}),
                             read(read_id="nh_filtered", passes=False))}

    def test_upset_counts_and_profiles(self):
        methods = ["charon", "deacon", "nohuman"]
        leaked = fc.leaked_reads("S1", self.tables())
        self.assertEqual(sorted(leaked["read_id"]), ["all", "c_only", "d_and_n"])
        upset = fc.upset_counts(leaked, methods)
        s1 = upset[(upset["sample"] == "S1") & (upset["category"] == "leaked")].set_index("methods")
        self.assertEqual(s1.loc["charon+deacon+nohuman", "n_reads"], 1)
        self.assertEqual(s1.loc["deacon+nohuman", "n_reads"], 1)
        self.assertEqual(s1.loc["charon", "n_reads"], 1)
        self.assertTrue(s1.loc["charon", "charon"] and not s1.loc["charon", "deacon"])
        by_cat = upset[(upset["category"] == "cannot_exclude")]
        self.assertEqual(set(by_cat["methods"]), {"charon", "deacon+nohuman"})
        pooled = upset[(upset["sample"] == "all") & (upset["category"] == "leaked")]
        self.assertEqual(pooled["n_reads"].sum(), 3)

        profiles = fc.overlap_profiles(leaked, methods)
        row = profiles[(profiles["sample"] == "all") & (profiles["category"] == "leaked")].set_index("group")
        self.assertEqual(row.loc["all_methods", "n_reads"], 1)
        self.assertEqual(row.loc["only_charon", "n_reads"], 1)
        self.assertEqual(row.loc["only_charon", "median_read_length"], 300)
        self.assertAlmostEqual(row.loc["only_charon", "median_read_gc"], 0.6)
        self.assertEqual(row.loc["only_deacon", "n_reads"], 0)
        self.assertAlmostEqual(leaked.set_index("read_id").loc["c_only", "read_gc"], 0.6)

    def test_profile_frame_has_gc_and_complexity_per_category(self):
        df = categorise(read(read_id="x", blast={"h": 900}, read_compression=0.3, read_gc=0.45, compression=0.31),
                        read(read_id="y", blast={"n": 900}))
        out = fc.profile_frame(df, "S1", "charon").set_index("read_id")
        self.assertEqual((out.loc["x", "category"], out.loc["x", "method"]), ("strong_human", "charon"))
        self.assertAlmostEqual(out.loc["x", "read_gc"], 0.45)
        self.assertAlmostEqual(out.loc["x", "read_compression"], 0.3)
        self.assertAlmostEqual(out.loc["x", "compression"], 0.31)
        self.assertTrue(pd.isna(out.loc["y", "read_gc"]))     # no read_gc for this read: empty, not an error
        old = fc.profile_frame(categorise(read(read_id="z")), "S1", "deacon")   # a table without the columns
        self.assertTrue(old["read_gc"].isna().all() and old["compression"].isna().all())


class BranchAColumns(unittest.TestCase):
    """The columns of the paper-blast-scope branch (its PR text, "Per-read columns")."""

    def test_pipeline_blast_flags_agree_with_own_thresholds(self):
        # the pipeline's tier 3 and 4 BLAST tests (evaluate.py: good_human_hit, human_specific), on a grid of hits
        rows = []
        for h in (np.nan, 500, 900, 1000):
            for n in (np.nan, 500, 920, 1000):
                for cov, pid in ((95, 99), (40, 99), (95, 80)):
                    for run in (True, False):
                        r = read(read_id=f"{h}_{n}_{cov}_{pid}_{run}", blast={"h": h, "cov": cov, "pid": pid, "n": n}
                                 if h == h else {"n": n} if n == n else None, blast_nonhuman_run=run)
                        has_h = h == h
                        r["blast_human_pass"] = has_h and cov >= 80 and pid >= 90
                        r["blast_human_specific"] = r["blast_human_pass"] and run and (n != n or h >= R * n)
                        rows.append(r)
        df = pd.DataFrame(rows)
        with_flags = fc.assign_categories(df, ratio=R)
        without = fc.assign_categories(df.drop(columns=["blast_human_pass", "blast_human_specific"]), ratio=R)
        self.assertFalse(with_flags["blast_tests_differ"].any())
        self.assertEqual(list(with_flags["category"]), list(without["category"]))
        self.assertEqual(list(with_flags["blast_state"]), list(without["blast_state"]))

    def test_pipeline_blast_flags_win(self):
        # the run used stricter thresholds than given here: its flags decide, and the difference is flagged
        out = categorise(read(blast={"h": 900, "cov": 85}, blast_human_pass=False, blast_human_specific=False)).iloc[0]
        self.assertEqual((out["category"], out["blast_state"], out["blast_tests_differ"]),
                         ("cannot_exclude", "B3", True))

    def test_both_with_human_secondary_binned_as_unmapped(self):
        # a human secondary has MAPQ 0, so human_aln_good is False: M2, treated as unmapped
        both = dict(map_state="both", human_aln_good=False, human_aln_type="secondary", human_aln_mapq=0,
                    nonhuman_aln_type="primary")
        self.assertEqual(category(blast={"n": 900}, **both), ("strong_non_human", "B7", "M4:non_human_only"))
        self.assertEqual(category(blast={"h": 900}, **both)[0], "strong_human")
        self.assertEqual(category(**both)[0], "cannot_exclude")

    def test_empty_map_state_not_assessed(self):
        out = categorise(read(map_state="", blast={"h": 900}), read(map_state=None)).reset_index()
        self.assertEqual(list(out["category"]), ["not_assessed", "not_assessed"])
        self.assertEqual(list(out["not_assessed_reason"]), ["not_mapped", "not_mapped"])

    def test_human_accs_fallback(self):
        reads = fc.read_level({"charon": categorise(read(read_id="x", blast={"h": 900}, human_accs="A:1-2;B:3-4"))})
        self.assertEqual(reads.loc["x", "human_hit"], "A:1-2;B:3-4")
        self.assertIn("(A:1-2)", fc.notes(reads.reset_index().iloc[0].to_dict()))

    def test_truth_check_fills_reads_no_method_kept(self):
        ids = ["m_removed", "h_ok"]
        truth = pd.DataFrame({"label": ["E. coli", "human"]}, index=ids)
        truth["truth"] = np.where(truth["label"] == "human", "human", "microbial")
        calls_by = {"charon": calls(ids, set(), set(ids)), "deacon": calls(ids, set(), set(ids))}
        check = categorise(read(read_id="m_removed", map_state="unmapped", blast={"n": 900}, truth="E. coli",
                                not_kept_by="charon,deacon"))
        table = fc.disagreement_table("S1", calls_by, fc.read_level({"charon": None, "truth_check": check}), truth)
        self.assertEqual(list(table["read_id"]), ["m_removed"])
        row = table.iloc[0]
        self.assertEqual((row["category"], row["not_kept_by"], row["call_charon"]),
                         ("strong_non_human", "charon,deacon", "removed"))
        self.assertIn("best non-human hit", row["notes"])


class CommandLine(unittest.TestCase):
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "out")
            os.makedirs(os.path.join(out, "S1"))
            ids = ["a", "b", "c", "d"]
            for method, kept_ids in (("charon", {"a", "b"}), ("deacon", {"a", "c"})):
                rows = [read(read_id=i, blast={"h": 900} if i == "a" else None) for i in sorted(kept_ids)]
                pd.DataFrame(rows).to_csv(os.path.join(out, "S1", f"S1_{method}_leaks.csv.gz"), index=False)
                c = calls(ids, kept_ids, set(ids) - kept_ids)
                c["read_length"], c["read_mean_q"] = 1000, 12.0
                c.to_csv(os.path.join(out, "S1", f"S1_{method}_calls.csv.gz"), index=False)
            # c is kept by deacon and removed by charon: in deacon's leaks and in the truth check, with the same result
            check = pd.DataFrame([read(read_id="c", truth="E. coli", not_kept_by="charon")])
            check.to_csv(os.path.join(out, "S1", "S1_truth_check.csv.gz"), index=False)
            truth = os.path.join(tmp, "truth.tsv")
            pd.DataFrame({"id": ids, "label": ["human", "human", "E. coli", "human"]}) \
                .to_csv(truth, sep="\t", index=False, header=False)
            results = os.path.join(tmp, "res")
            subprocess.run([sys.executable, os.path.join(ANALYSIS, "five_categories.py"), "--outdir", out,
                            "--methods", "charon", "deacon", "--truth_tsv", truth, "--results", results],
                           check=True, capture_output=True, text=True, cwd=tmp)
            per_sample = pd.read_csv(os.path.join(results, "categories_per_sample.tsv"), sep="\t")
            charon = per_sample[per_sample["method"] == "charon"].set_index("category")
            self.assertEqual(charon.loc["strong_human", "n_reads"], 1)
            self.assertEqual(charon.loc["cannot_exclude", "per_million_reads"], 250_000)   # 1 of 4 input reads
            self.assertEqual(charon.loc["strong_human", "bases_per_gb"], 250_000_000)
            self.assertIn("human_aligned_bases_per_gb", per_sample.columns)
            for name in ("categories_pooled.tsv", "combinations.tsv", "aligned_bases_per_sample.tsv",
                         "aligned_bases_pooled.tsv", "guard_escape_per_sample.tsv", "guard_escape_pooled.tsv", "filtered_extrapolation.tsv",
                         "leak_overlap_upset.tsv", "leak_overlap_profiles.tsv", "leak_overlap_reads.tsv.gz",
                         "category_reads.tsv.gz"):
                self.assertTrue(os.path.exists(os.path.join(results, name)), name)
            reads = pd.read_csv(os.path.join(results, "category_reads.tsv.gz"), sep="\t")
            self.assertEqual(sorted(zip(reads["method"], reads["read_id"])),
                             [("charon", "a"), ("charon", "b"), ("deacon", "a"), ("deacon", "c")])
            self.assertIn("read_gc", reads.columns)
            dis = pd.read_csv(os.path.join(results, "disagreements", "S1_disagreements.tsv.gz"), sep="\t")
            # a, b human kept by charon; a, c: a human kept by deacon, c microbial kept (agrees)
            self.assertEqual(sorted(dis["read_id"]), ["a", "b", "c"])
            c_row = dis.set_index("read_id").loc["c"]
            self.assertEqual((c_row["call_charon"], c_row["category"], c_row["not_kept_by"]),
                             ("removed", "cannot_exclude", "charon"))
            self.assertFalse(c_row["category_conflict"])


if __name__ == "__main__":
    unittest.main()
