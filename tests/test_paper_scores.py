"""Tests of the scripts (charon_scores.py, hall_fate.py, leak_references.py,
annotation_enrichment.py, identifying_content.py, bands_groups.py, paper_common.py) and of the band and group outputs
added to five_categories.py, on made-up tables. Run from the repository root with

    python -m unittest discover -s tests
"""
import os
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

ANALYSIS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis")
sys.path.insert(0, ANALYSIS)
import annotation_enrichment as ae  # noqa: E402
import bands_groups as bg  # noqa: E402
import charon_scores as cs  # noqa: E402
import five_categories as fc  # noqa: E402
import hall_fate as hf  # noqa: E402
import identifying_content as ic  # noqa: E402
import leak_references as lr  # noqa: E402
import paper_common as pc  # noqa: E402


def kept_read(read_id, category_case="strong", passes=True, **extra):
    """A kept read whose five category is fixed by category_case: strong (M1 B2 -> strong_human), weak (M1 no hit ->
    weak_human), cannot (unmapped no hit -> cannot_exclude), nonhuman (non-human contig -> strong_non_human),
    weak_nonhuman (unmapped, non-human higher)."""
    row = {"read_id": read_id, "classification": "microbial", "status": "C", "map_state": "human_good",
           "passes_filter": passes, "blast_sampled": False, "blast_searched": True, "blast_failed": False,
           "blast_nonhuman_run": True, "human_bitscore": np.nan, "human_qcov": np.nan, "human_pident": np.nan,
           "nonhuman_bitscore": np.nan, "read_length": 1000, "read_mean_q": 12.0}
    if category_case == "strong":
        row.update(human_bitscore=500, human_qcov=95, human_pident=99)
    elif category_case == "cannot":
        row.update(map_state="unmapped")
    elif category_case == "nonhuman":
        row.update(map_state="non_human", blast_searched=False)
    elif category_case == "weak_nonhuman":
        row.update(map_state="unmapped", human_bitscore=100, human_qcov=50, human_pident=90, nonhuman_bitscore=300)
    row.update(extra)
    return row


def charon_row(read_id, call, confidence, p_micro=0.9, compression=0.5, mu=0.5, passes=True):
    status = {"human": "C", "microbial": "C", "uncalled": "U", "filtered": "F"}[call]
    cls = call if call in ("human", "microbial") else ""
    return {"read_id": read_id, "status": status, "classification": cls, "confidence": confidence,
            "p_human": 1 - p_micro, "p_microbial": p_micro, "human_prop": 1 - p_micro, "microbial_prop": p_micro,
            "human_unique_prop": 0.1, "microbial_unique_prop": mu, "compression": compression,
            "read_length": 1000, "read_mean_q": 12.0, "passes_filter": passes}


def write(df, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False)


class TestBandsGroups(unittest.TestCase):
    def test_band_names_edges_and_missing(self):
        b = bg.band(pd.Series([3, 7, 7.5, 9.99, 10, 25, np.nan]), [7, 8, 9, 10], "q")
        self.assertEqual(list(b), ["q0-7", "q7-8", "q7-8", "q9-10", "q10+", "q10+", "na"])
        self.assertEqual(bg.band_order([70, 140], "len"), ["len0-70", "len70-140", "len140+"])

    def test_add_bands(self):
        df = bg.add_bands(pd.DataFrame({"read_mean_q": [8.5], "read_length": [150]}), [7, 9], [140, 500])
        self.assertEqual((df["quality_band"][0], df["length_band"][0]), ("q7-9", "len140-500"))

    def test_first_group_size(self):
        g = bg.load_groups(SimpleNamespace(sample_groups=None, first_group_size=2), ["a", "b", "c"])
        self.assertEqual(g, {"a": "first_2", "b": "first_2", "c": "later_1"})

    def test_group_file_and_views(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "g.tsv")
            with open(p, "w") as f:
                f.write("sample\tgroup\na\ttuning\nb\theld_out\n")
            g = bg.load_groups(SimpleNamespace(sample_groups=p, first_group_size=None), ["a", "b"])
        self.assertEqual(g, {"a": "tuning", "b": "held_out"})
        df = pd.DataFrame({"sample": ["a", "b", "b"]})
        views = dict((k, len(v)) for k, v in bg.group_views(df, g))
        self.assertEqual(views, {"all": 3, "tuning": 1, "held_out": 2})
        self.assertEqual([k for k, _ in bg.group_views(df, {})], ["all"])


class TestFiveCategoriesExtensions(unittest.TestCase):
    def reads(self):
        df = pd.DataFrame([kept_read("a", "strong", read_mean_q=7.5), kept_read("b", "weak", read_mean_q=11),
                           kept_read("c", "strong", read_mean_q=5, passes=False, blast_sampled=True),
                           kept_read("d", "strong", read_mean_q=5, passes=False)])
        return fc.assign_categories(df)

    def test_count_by_band(self):
        rows = pd.DataFrame(fc.count_by_band(self.reads(), "S", "m", {"n_input_reads": 1e6, "input_bases": 1e9},
                                             [7, 8, 10], [140]))
        q = rows[(rows["band_type"] == "quality")].set_index(["band", "category"])
        self.assertEqual(q.loc[("q7-8", "strong_human"), "n_reads"], 1)
        self.assertEqual(q.loc[("q10+", "weak_human"), "n_reads"], 1)
        # below the cutoff: the sampled read keeps its category, the other is not assessed
        self.assertEqual(q.loc[("q0-7", "strong_human"), "n_sampled"], 1)
        self.assertEqual(q.loc[("q0-7", "not_assessed"), "n_filtered_not_sampled"], 1)
        self.assertEqual(q.loc[("q0-7", "possible_human"), "n_reads"], 1)
        length = rows[rows["band_type"] == "length"].set_index(["band", "category"])
        self.assertEqual(length.loc[("len140+", "possible_human"), "n_reads"], 3)

    def test_pool_groups(self):
        per = pd.DataFrame([{"sample": s, "method": "m", "category": "strong_human", "n_reads": k,
                             "n_input_reads": 1000, "bases": 0, "input_bases": 1, "per_million_reads": k * 1000}
                            for s, k in (("a", 1), ("b", 3))])
        pooled = fc.pool(per, {"a": "first_1", "b": "later_1"}).set_index("group")
        self.assertEqual(pooled.loc["all", "n_reads"], 4)
        self.assertEqual(pooled.loc["first_1", "n_reads"], 1)
        self.assertEqual(pooled.loc["later_1", "n_reads"], 3)
        self.assertEqual(list(fc.pool(per)["group"]), ["all"])

    def test_pool_by_band(self):
        rows = pd.DataFrame(fc.count_by_band(self.reads(), "S", "m", {"n_input_reads": 1e6, "input_bases": 1e9}))
        p = fc.pool_by_band(rows)
        self.assertTrue({"per_million_lo", "per_million_hi", "group"} <= set(p.columns))


class TestStratifiedEstimate(unittest.TestCase):
    def test_scale_and_exact(self):
        smp = pd.DataFrame({"stratum": ["s1"] * 4 + ["s2"] * 2, "x": [1, 1, 0, 0, 1, 1]})
        e = pc.stratified_estimate(smp, {"s1": 100, "s2": 10, "s3": 5}, {"x": smp["x"].eq(1)}, {"x": 3})["x"]
        self.assertAlmostEqual(e["estimate"], 50 + 10 + 3)
        self.assertEqual(e["unestimated"], 5)
        self.assertLess(e["lo"], e["estimate"])
        self.assertGreater(e["hi"], e["estimate"])

    def test_census_has_no_width(self):
        smp = pd.DataFrame({"stratum": ["s"] * 10, "x": [True] * 3 + [False] * 7})
        e = pc.stratified_estimate(smp, {"s": 10}, {"x": smp["x"]})["x"]
        self.assertAlmostEqual(e["lo_normal"], 3)
        self.assertAlmostEqual(e["hi_normal"], 3)


class TestCharonTable(unittest.TestCase):
    def test_calls_reason_side_filter(self):
        raw = pd.DataFrame([charon_row("h", "human", 20, p_micro=0.1), charon_row("m", "microbial", 30),
                            charon_row("g", "uncalled", 2, compression=0.1, mu=0.1),
                            charon_row("l", "uncalled", 3, p_micro=0.8), charon_row("lh", "uncalled", 3, p_micro=0.2),
                            charon_row("f", "filtered", np.nan, passes=False)])
        t = cs.charon_table(raw).set_index("read_id")
        self.assertEqual(list(t["charon_call"]), ["human", "microbial", "uncalled", "uncalled", "uncalled", "filtered"])
        self.assertEqual(t.loc["g", "uncalled_reason"], "guard")
        self.assertEqual(t.loc["l", "uncalled_reason"], "low_confidence")
        self.assertEqual(t.loc["m", "uncalled_reason"], "")
        self.assertEqual(t.loc["l", "side"], "microbial")
        self.assertEqual(t.loc["lh", "side"], "human")
        self.assertTrue(t["uncalled_reason_recomputed"].all())

    def test_c1_scores_table(self):
        raw = pd.DataFrame([charon_row("m", "microbial", 30), charon_row("u", "uncalled", 3),
                            charon_row("f", "filtered", np.nan, passes=False)]).drop(columns="classification")
        raw["call"] = ["microbial", "unclassified", "filtered"]
        raw["uncalled_reason"] = ["", "low_confidence", ""]
        raw["confidence_band"] = ["conf7+", "conf2-4", ""]
        t = cs.charon_table(raw)
        self.assertEqual(list(t["charon_call"]), ["microbial", "uncalled", "filtered"])
        self.assertFalse(t["uncalled_reason_recomputed"][0])
        self.assertEqual(cs.uncalled_stratum(t[t["charon_call"] == "uncalled"]).iloc[0], "conf2-4_low_confidence")

    def test_given_reason_wins(self):
        raw = pd.DataFrame([charon_row("g", "uncalled", 2, compression=0.1, mu=0.1)])
        raw["uncalled_reason"] = "low_confidence"
        self.assertEqual(cs.charon_table(raw)["uncalled_reason"][0], "low_confidence")

    def test_host_only_names_and_filter_from_q(self):
        raw = pd.DataFrame([{"read_id": "a/1", "status": "C", "classification": "non_host", "confidence": 9,
                             "p_host": 0.1, "p_non_host": 0.9, "length": 100, "mean_quality": 12}])
        t = cs.charon_table(raw, min_length=140)
        self.assertEqual((t["read_id"][0], t["charon_call"][0], t["p_microbial"][0]), ("a", "microbial", 0.9))
        self.assertFalse(t["passes_filter"][0])

    def test_release_rule(self):
        t = cs.charon_table(pd.DataFrame([
            charon_row("m10", "microbial", 10), charon_row("m7", "microbial", 7),
            charon_row("u5", "uncalled", 5), charon_row("u5h", "uncalled", 5, p_micro=0.2),
            charon_row("g5", "uncalled", 5, compression=0.1, mu=0.1), charon_row("h9", "human", 9, p_micro=0.1),
            charon_row("m8f", "microbial", 8, passes=False)])).set_index("read_id")
        rel = lambda t_, **kw: set(t.index[cs.released_at(t.reset_index(), t_, 7, **kw).values])  # noqa: E731
        self.assertEqual(rel(7), {"m10", "m7"})                     # the default reproduces the calls
        self.assertEqual(rel(8), {"m10"})                           # stricter drops called reads
        self.assertEqual(rel(5), {"m10", "m7", "u5"})               # looser adds low-confidence microbial-side reads
        self.assertEqual(rel(5, release_guard=True), {"m10", "m7", "u5", "g5"})
        self.assertEqual(rel(6, release_guard=True), {"m10", "m7"})
        self.assertIn("m8f", rel(0, apply_filter=False))
        self.assertNotIn("m8f", rel(0))

    def test_guard_released_at_any_threshold(self):
        # with the guard switched off, a confident guard read is released at the default threshold and above
        t = cs.charon_table(pd.DataFrame([charon_row("g20", "uncalled", 20, compression=0.1, mu=0.1),
                                          charon_row("g20h", "uncalled", 20, p_micro=0.2, compression=0.1, mu=0.1),
                                          charon_row("u8", "uncalled", 8)]))
        rel = lambda t_, g: set(t["read_id"][cs.released_at(t, t_, 7, g).values])  # noqa: E731
        self.assertEqual(rel(7, False), set())
        self.assertEqual(rel(7, True), {"g20"})
        self.assertEqual(rel(25, True), set())
        self.assertEqual(rel(0, False), set())   # u8: low confidence above the default is never released

    def test_call_with_reason(self):
        t = cs.charon_table(pd.DataFrame([charon_row("g", "uncalled", 1, compression=0.1, mu=0.1),
                                          charon_row("l", "uncalled", 1), charon_row("h", "human", 20)]))
        self.assertEqual(list(cs.call_with_reason(t)), ["uncalled_guard", "uncalled_low_confidence", "human"])


def uncalled_tables():
    """Scores for 10 uncalled passing reads (6 low confidence conf 3, 4 guard conf 1) plus 2 called; an uncalled
    table with all 10 mapped: 1 non-human contig (unsampled), 3 low-confidence sampled (2 strong human, 1 cannot
    exclude), 2 guard sampled (1 weak non-human, 1 not assessed: BLAST failed)."""
    rows = [charon_row(f"l{i}", "uncalled", 3) for i in range(6)] + \
           [charon_row(f"g{i}", "uncalled", 1, compression=0.1, mu=0.1) for i in range(4)] + \
           [charon_row("m", "microbial", 20), charon_row("h", "human", 20, p_micro=0.1)]
    charon = cs.charon_table(pd.DataFrame(rows))
    unc = [kept_read("l0", "strong", blast_sampled=True), kept_read("l1", "strong", blast_sampled=True),
           kept_read("l2", "cannot", blast_sampled=True), kept_read("l3", "nonhuman"),
           kept_read("l4", "cannot", blast_searched=False), kept_read("l5", "cannot", blast_searched=False),
           kept_read("g0", "weak_nonhuman", blast_sampled=True),
           kept_read("g1", "cannot", blast_sampled=True, blast_searched=False, blast_failed=True),
           kept_read("g2", "cannot", blast_searched=False), kept_read("g3", "cannot", blast_searched=False)]
    unc = pd.DataFrame(unc)
    unc["classification"] = ""
    unc["status"] = "U"
    return charon, unc


class TestUncalled(unittest.TestCase):
    def test_context_and_estimates(self):
        charon, unc = uncalled_tables()
        ctx = cs.uncalled_context(unc, charon)
        self.assertEqual(ctx["populations"], {"conf2-4_low_confidence": 5, "conf0-2_guard": 4})  # 6 minus 1 non-human
        self.assertEqual(len(ctx["sample"]), 4)       # the failed BLAST is not in the sample
        rows = pd.DataFrame(cs.uncalled_estimates(ctx, "S", 1e6))
        r = rows[rows["level"] == "reason"].set_index(["uncalled_reason", "category"])
        self.assertAlmostEqual(r.loc[("low_confidence", "strong_human"), "estimate"], 5 * 2 / 3)
        self.assertAlmostEqual(r.loc[("low_confidence", "strong_non_human"), "estimate"], 1)   # exact, non-human
        self.assertAlmostEqual(r.loc[("guard", "weak_non_human"), "estimate"], 4)
        self.assertAlmostEqual(r.loc[("all", "possible_human"), "estimate"], 5)
        self.assertEqual(r.loc[("all", "possible_human"), "population"], 10)
        self.assertAlmostEqual(r.loc[("all", "possible_human"), "estimate_per_million"], 5)

    def test_strata_table_populations(self):
        charon, unc = uncalled_tables()
        ctx = cs.uncalled_context(unc, charon, {"conf2-4_low_confidence": 60, "conf0-2_guard": 40})
        self.assertEqual(ctx["populations"]["conf2-4_low_confidence"], 60)   # n_reads: BLAST candidates only

    def test_unmapped_outside_without_blast_unmapped(self):
        charon, unc = uncalled_tables()
        unmapped = unc["map_state"] == "unmapped"
        unc.loc[unmapped, "blast_sampled"] = False
        unc.loc[unmapped, "blast_searched"] = False
        ctx = cs.uncalled_context(unc, charon)
        self.assertEqual(ctx["populations"], {"conf2-4_low_confidence": 2})       # l0, l1 (human alignment)
        self.assertEqual(ctx["outside"], {"conf2-4_low_confidence": 3, "conf0-2_guard": 4})
        rows = pd.DataFrame(cs.uncalled_estimates(ctx, "S", 1e6))
        r = rows[(rows["level"] == "reason") & (rows["category"] == "possible_human")].set_index("uncalled_reason")
        self.assertEqual(r.loc["all", "not_in_blast_population"], 7)

    def test_failing_filter_left_out(self):
        charon, unc = uncalled_tables()
        unc.loc[unc["read_id"] == "l4", "passes_filter"] = False
        ctx = cs.uncalled_context(unc, charon)
        self.assertEqual(ctx["populations"]["conf2-4_low_confidence"], 4)

    def test_own_stratum_column(self):
        charon, unc = uncalled_tables()
        unc["uncalled_stratum"] = "x"
        ctx = cs.uncalled_context(unc, charon)
        self.assertEqual(set(ctx["sample"]["stratum"]), {"x"})

    def test_pool_estimates_groups(self):
        rows = [{"sample": s, "level": "reason", "stratum": "all", "uncalled_reason": "all", "category": "c",
                 "population": 10, "n_sampled_assessed": 2, "estimate": e, "lo": 0, "hi": 9, "unestimated": 0,
                 "n_input_reads": 1e6} for s, e in (("a", 1), ("b", 2))]
        p = pd.DataFrame(cs.pool_estimates(rows, {"a": "g1", "b": "g2"}, ["level", "stratum", "uncalled_reason",
                                                                           "category"])).set_index("sample")
        self.assertEqual(p.loc["all", "estimate"], 3)
        self.assertEqual(p.loc["g2", "estimate"], 2)


class TestScoresVsCategories(unittest.TestCase):
    def test_scores_by_category(self):
        df = pd.DataFrame({"sample": ["a", "a", "b"], "category": ["strong_human", "weak_human", "strong_human"],
                           **{f: [1.0, 3.0, 5.0] for f in pc.SCORE_FIELDS}})
        out = cs.scores_by_category({"charon_kept": df}, {"a": "g"})
        r = out[(out["sample"] == "all") & (out["score"] == "confidence")].set_index("category")
        self.assertEqual(r.loc["strong_human", "n"], 2)
        self.assertEqual(r.loc["strong_human", "median"], 3.0)
        self.assertEqual(r.loc["possible_human", "n"], 3)
        self.assertEqual(r.loc["not_assessed", "n"], 0)
        self.assertIn("g", set(out["sample"]))

    def test_comparator_calls(self):
        df = pd.DataFrame({"sample": "a", "method": "deacon", "category": ["strong_human"] * 4,
                           "charon_call_reason": ["uncalled_low_confidence"] * 3 + ["human"],
                           **{f: 1.0 for f in pc.SCORE_FIELDS}})
        out = cs.comparator_calls(df, {}).set_index(["sample", "category", "charon_call"])
        self.assertEqual(out.loc[("all", "strong_human", "uncalled_low_confidence"), "n_reads"], 3)
        self.assertAlmostEqual(out.loc[("a", "strong_human", "human"), "fraction"], 0.25)
        self.assertEqual(out.loc[("a", "strong_human", "missing"), "n_reads"], 0)

    def test_calibration(self):
        kept = pd.DataFrame({"sample": "a", "category": ["strong_human", "strong_non_human", "strong_non_human",
                                                         "not_assessed"], "confidence": [8, 8, 40, 40]})
        charon, unc = uncalled_tables()
        ctx = cs.uncalled_context(unc, charon)
        out = cs.calibration(kept, {"a": ctx}, None, [10, 30], {})
        k = out[out["population"] == "charon_kept"].set_index(["confidence_bin", "category"])
        self.assertAlmostEqual(k.loc[("conf0-10", "strong_human"), "fraction"], 0.5)
        self.assertEqual(k.loc[("conf30+", "strong_non_human"), "n_bin"], 1)      # not assessed left out
        u = out[out["population"] == "charon_uncalled_weighted"].set_index(["confidence_bin", "category"])
        # weights: low confidence stratum 5/3 per read, guard 4/1: strong human 2*5/3 of 5 + 4
        self.assertAlmostEqual(u.loc[("conf0-10", "strong_human"), "fraction"], (10 / 3) / 9)


class TestMatchedRecall(unittest.TestCase):
    def hall(self):
        rows = [charon_row("m1", "microbial", 20), charon_row("m2", "microbial", 8), charon_row("m3", "uncalled", 4),
                charon_row("m4", "uncalled", 1, compression=0.1, mu=0.1), charon_row("h1", "human", 30, p_micro=0.1),
                charon_row("h2", "uncalled", 5)]
        truth = pd.Series({"m1": "microbial", "m2": "microbial", "m3": "microbial", "m4": "microbial",
                           "h1": "human", "h2": "human"})
        return cs.charon_table(pd.DataFrame(rows)), truth

    def test_hall_curve(self):
        charon, truth = self.hall()
        c = pd.DataFrame(cs.hall_curve(charon, truth, [0, 4, 7, 10], 7)).set_index("threshold")
        self.assertAlmostEqual(c.loc[7, "recall"], 0.5)
        self.assertAlmostEqual(c.loc[10, "recall"], 0.25)
        self.assertAlmostEqual(c.loc[4, "recall"], 0.75)
        self.assertEqual(c.loc[4, "human_released"], 1)    # h2, uncalled conf 5, microbial side
        self.assertAlmostEqual(c.loc[0, "recall"], 0.75)   # the guard read stays held back
        g = pd.DataFrame(cs.hall_curve(charon, truth, [0, 4, 7], 7, release_guard=True)).set_index("threshold")
        self.assertAlmostEqual(g.loc[0, "recall"], 1.0)    # guard switched off: m4 (confidence 1) released at 0
        self.assertAlmostEqual(g.loc[4, "recall"], 0.75)

    def test_comparator_recall_with_filter(self):
        calls = pd.DataFrame({"read_id": ["m1", "m2", "m3", "h1"], "status": "C",
                              "classification": ["microbial", "microbial", "human", "microbial"],
                              "passes_filter": [True, False, True, True]})
        truth = pd.Series({"m1": "microbial", "m2": "microbial", "m3": "microbial", "m4": "microbial",
                           "h1": "human"})
        r = cs.comparator_recall(calls, truth)
        self.assertAlmostEqual(r["recall"], 0.25)
        self.assertEqual(r["human_released"], 1)
        self.assertAlmostEqual(cs.comparator_recall(calls, truth, apply_filter=False)["recall"], 0.5)

    def test_matched_threshold(self):
        curve = pd.DataFrame({"threshold": [0, 4, 7, 10], "recall": [0.75, 0.75, 0.5, 0.25]})
        self.assertEqual(cs.matched_threshold(curve, 0.5), (7, True))
        self.assertEqual(cs.matched_threshold(curve, 0.6), (4, True))
        self.assertEqual(cs.matched_threshold(curve, 0.9), (0, False))

    def test_hprc_curve_exact_and_estimated(self):
        charon, unc = uncalled_tables()
        ctx = cs.uncalled_context(unc, charon)
        kept = pd.DataFrame({"category": ["strong_human", "strong_non_human"], "confidence": [8, 20]})
        rows = pd.DataFrame(cs.hprc_curve_sample(kept, ctx, [2, 7, 10], 7)).set_index(["threshold", "category"])
        self.assertEqual(rows.loc[(7, "confirmed_human"), "estimate"], 1)
        self.assertEqual(rows.loc[(10, "confirmed_human"), "estimate"], 0)
        # at 2 the low-confidence uncalled stratum (conf 3) is released: 5 * 2/3 strong human estimated
        self.assertAlmostEqual(rows.loc[(2, "confirmed_human"), "estimate"], 1 + 10 / 3)
        self.assertAlmostEqual(rows.loc[(2, "strong_non_human"), "estimate"], 1 + 1)   # the exact non-human read
        self.assertTrue(rows.loc[(2, "confirmed_human"), "uncalled_estimated"])
        self.assertFalse(rows.loc[(7, "confirmed_human"), "uncalled_estimated"])
        g = pd.DataFrame(cs.hprc_curve_sample(kept, ctx, [0, 2, 7], 7, release_guard=True)) \
            .set_index(["threshold", "category"])
        self.assertAlmostEqual(g.loc[(0, "weak_non_human"), "estimate"], 4)    # the guard stratum (confidence 1)
        self.assertAlmostEqual(g.loc[(2, "weak_non_human"), "estimate"], 0)
        self.assertTrue(g.loc[(7, "confirmed_human"), "uncalled_estimated"])
        self.assertAlmostEqual(g.loc[(7, "confirmed_human"), "estimate"], 1)

    def test_matched_table(self):
        curves = {"H": pd.DataFrame({"guard": ["held", "held", "released", "released"],
                                     "threshold": [4.0, 7.0, 4.0, 7.0], "recall": [0.8, 0.5, 0.9, 0.75],
                                     "is_default": [False, True, False, True]})}
        comp = {("H", "deacon"): {"recall": 0.7, "recall_lo": 0.6, "recall_hi": 0.8}}
        hprc = pd.DataFrame([{"sample": "all", "guard": g, "threshold": t, "category": c,
                              "estimate_per_million": v + (10 if g == "released" else 0),
                              "lo_per_million": v, "hi_per_million": v}
                             for g in ("held", "released") for t, v in ((4.0, 3.0), (7.0, 1.0))
                             for c in ("possible_human", "confirmed_human")])
        leaks = pd.DataFrame([{"sample": "all", "method": "deacon", "category": c, "per_million": 9.0,
                               "per_million_lo": 8.0, "per_million_hi": 10.0}
                              for c in ("possible_human", "confirmed_human")])
        table = cs.matched_table(curves, comp, hprc, leaks, 7.0).set_index("guard")
        self.assertEqual(table.loc["released", "matched_threshold"], 7.0)     # 0.75 >= 0.7 at the default
        self.assertEqual(table.loc["released", "charon_matched_possible_human_per_million"], 11.0)
        t = table.loc["held"]
        self.assertEqual(t["matched_threshold"], 4.0)
        self.assertEqual(t["charon_matched_possible_human_per_million"], 3.0)
        self.assertEqual(t["charon_default_possible_human_per_million"], 1.0)
        self.assertEqual(t["comparator_possible_human_per_million"], 9.0)


class TestHallFate(unittest.TestCase):
    def test_fates(self):
        calls = pd.DataFrame({"read_id": ["a", "b", "c", "d", "e"], "status": ["C", "U", "F", "C", "C"],
                              "classification": ["microbial", "", "", "human", "microbial"],
                              "read_length": [1000, 1000, 50, 1000, 100], "read_mean_q": [12, 12, 3, 12, 12],
                              "passes_filter": [True, True, False, True, False]})
        ids = pd.Index(["a", "b", "c", "d", "e", "z"])
        f = hf.method_fates(calls, ids)
        self.assertEqual(list(f["fate"]), ["released", "uncalled", "filtered", "called_human", "filtered", "missing"])
        self.assertEqual(hf.method_fates(calls, ids, apply_filter=False)["fate"]["e"], "released")
        truth = pd.Series("microbial", index=ids)
        rows = pd.DataFrame(hf.fate_rows(f, truth, {"method": "m"})).set_index(["truth_class", "fate"])
        self.assertEqual(rows.loc[("microbial", "filtered"), "n_reads"], 2)
        self.assertAlmostEqual(rows.loc[("microbial", "released"), "fraction"], 1 / 6)

    def test_by_band(self):
        f = pc.add_bands(pd.DataFrame({"fate": ["released", "filtered"], "read_length": [1000, 1000],
                                       "read_mean_q": [12, 5]}, index=["a", "b"]))
        rows = pd.DataFrame(hf.fate_rows(f, pd.Series("microbial", index=f.index), {},
                                         {"quality": "quality_band"}))
        q = rows[(rows["band_type"] == "quality") & (rows["truth_class"] == "microbial")].set_index(["band", "fate"])
        self.assertEqual(q.loc[("q0-7", "filtered"), "n_reads"], 1)
        self.assertEqual(q.loc[("q10+", "released"), "n_reads"], 1)


def categorised(rows):
    df = fc.assign_categories(pd.DataFrame(rows))
    return df[fc.kept(df)]


class TestLeakReferences(unittest.TestCase):
    def test_references(self):
        a = categorised([kept_read("r1", "strong", nonhuman_bitscore=100, nonhuman_acc="NZ_1", nonhuman_name="E. coli",
                                   nonhuman_taxid=562),
                         kept_read("r2", "strong"), kept_read("r3", "weak", nonhuman_bitscore=50,
                                                              nonhuman_acc="NZ_2", nonhuman_name="", nonhuman_taxid=1),
                         kept_read("r4", "nonhuman")])
        b = categorised([kept_read("r1", "strong", nonhuman_bitscore=100, nonhuman_acc="NZ_1",
                                   nonhuman_name="E. coli", nonhuman_taxid=562)])
        reads = lr.leaked_with_refs("S", {"x": a, "y": b})
        self.assertEqual(set(reads["read_id"]), {"r1", "r2", "r3"})
        r1 = reads[reads["read_id"] == "r1"].iloc[0]
        self.assertTrue(r1["leaked_by_all"])
        self.assertEqual(reads.set_index(["method", "read_id"]).loc[("x", "r2"), "nonhuman_acc"], lr.NO_HIT)
        self.assertEqual(reads.set_index(["method", "read_id"]).loc[("x", "r3"), "nonhuman_name"], "unknown")
        out = lr.reference_counts(reads, {})
        c = out[(out["method"] == "any") & (out["category_set"] == "confirmed_human")
                & (out["level"] == "accession")].set_index("reference")
        self.assertEqual(c.loc["NZ_1", "n_reads"], 1)
        self.assertEqual(c.loc["NZ_1", "n_leaked_by_all_methods"], 1)
        self.assertAlmostEqual(c.loc[lr.NO_HIT, "fraction"], 0.5)
        p = out[(out["method"] == "x") & (out["category_set"] == "possible_human") & (out["level"] == "name")]
        self.assertEqual(p["n_reads"].sum(), 3)


class TestAnnotationEnrichment(unittest.TestCase):
    def test_classify(self):
        self.assertEqual(ae.classify("Satellite/centr"), "satellite")
        self.assertEqual(ae.classify("hsat2"), "satellite")
        self.assertEqual(ae.classify("Simple_repeat"), "simple_repeat")
        self.assertEqual(ae.classify("(CAG)n"), "simple_repeat")
        self.assertEqual(ae.classify("LINE/L1"), "other_repeat")
        self.assertEqual(ae.classify(""), "unique")
        self.assertEqual(ae.classify(np.nan), "unique")

    def test_pipeline_background_file(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "annotation"))
            pd.DataFrame({"class": ae.CLASSES, "bases": [1, 2, 3, 4], "fraction": [.1, .2, .3, .4]}).to_csv(
                os.path.join(d, "annotation", "annotation_background.tsv"), sep="\t", index=False)
            bg_ = ae.load_background(SimpleNamespace(outdir=d, background_tsv=None, annotation_bed=None,
                                                     genome_fai=None))
        self.assertEqual(bg_, {"satellite": 1, "simple_repeat": 2, "other_repeat": 3, "unique": 4})

    def test_background_priority(self):
        bed = pd.DataFrame({"chrom": "c", "start": [0, 10, 50], "end": [30, 20, 60],
                            "class": ["other_repeat", "satellite", "simple_repeat"]})
        bg_ = ae.background_from_bed(bed, {"c": 100, "d": 10})
        self.assertEqual(bg_, {"satellite": 10, "simple_repeat": 10, "other_repeat": 20, "unique": 70})

    def test_enrichment(self):
        rows = [kept_read("a", "strong", annot_class="satellite"),
                kept_read("b", "strong", annot_class="unique"),
                kept_read("c", "weak", annot_class="other_repeat"),
                kept_read("d", "cannot", annot_class=""),
                kept_read("e", "nonhuman", annot_class=""),
                kept_read("f", "weak", annot_class="")]
        reads = ae.class_reads("S", {"m": categorised(rows)})
        self.assertEqual(dict(zip(reads["read_id"], reads["annotation_class"])),
                         {"a": "satellite", "b": "unique", "c": "other_repeat", "d": "t2t_unmapped",
                          "f": "unannotated"})
        bgd = {"satellite": 10, "simple_repeat": 10, "other_repeat": 30, "unique": 50}
        out = ae.enrichment(reads, bgd, {})
        r = out[(out["method"] == "m") & (out["category"] == "possible_human")].set_index("annotation_class")
        self.assertAlmostEqual(r.loc["satellite", "fraction"], 1 / 3)
        self.assertAlmostEqual(r.loc["satellite", "enrichment"], (1 / 3) / 0.1)
        self.assertAlmostEqual(r.loc["t2t_unmapped", "fraction"], 1 / 5)
        self.assertEqual(r.loc["unannotated", "n_reads"], 1)
        self.assertTrue(np.isnan(r.loc["t2t_unmapped", "enrichment"]))
        c = out[(out["method"] == "m") & (out["category"] == "confirmed_human")].set_index("annotation_class")
        self.assertEqual(c.loc["unique", "n_reads"], 1)


class TestIdentifyingContent(unittest.TestCase):
    @staticmethod
    def write_text(path, text):
        with open(path, "w") as f:
            f.write(text)
        return path

    def sites(self):
        return pd.DataFrame({"read_id": ["a", "b"], "kept_by": ["m", "m"], "donor_hap": ["hap1", "hap2"],
                             "n_compared_t2t": [480, 290], "n_ref_diff_t2t": [5, 2], "n_donor_sites_t2t": [2, 1],
                             # the T2T mapping reference names chr1 by its RefSeq accession
                             "donor_sites_t2t": ["NC_060925.1:10:A>G;NC_060925.1:30:G>T", "NC_060925.1:10:A>G"]})

    def variants(self):
        return {"chr1:10:A>G": 0.001, "chr1:9:G>A": 0.5}

    def test_contig(self):
        for name in ("NC_060925.1", "CP068277.2", "CHM13#0#chr1", "CHM13.chr1", "chr1", "1"):
            self.assertEqual(ic.contig(name), "chr1")
        self.assertEqual([ic.contig(n) for n in ("NC_060946.1", "CP068256.2", "NC_060947.1", "CP068255.2",
                                                 "NC_060948.1", "CP086569.2", "MT", "CP068254.1")],
                         ["chr22", "chr22", "chrX", "chrX", "chrY", "chrY", "chrM", "chrM"])
        self.assertEqual(ic.contig("JAGYVL020000058.1"), "JAGYVL020000058.1")

    def test_parse_and_sites(self):
        self.assertEqual(ic.parse_sites("CHM13#0#chr1:5:a>g;;NC_060947.1:7:C>T"), ["chr1:5:A>G", "chrX:7:C>T"])
        self.assertEqual(ic.parse_sites(np.nan), [])
        s = ic.site_summary(self.sites())
        self.assertEqual(s.loc["a", "donor_sites"], 2)
        self.assertEqual(s.loc["a", "donor_site_keys"], {"chr1:10:A>G", "chr1:30:G>T"})

    def test_donor_variants_file(self):
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "S.tsv"), "w") as f:
                f.write("CHM13#0#chr1\t1\tA\tG\t0|1\t0.001\nchr1\t3\tAT\tA\t0|1\t0.2\n"
                        "chr1\t4\tG\tA\t0|0\t0.3\nchr1\t9\tG\tA\t1|1\t.\nchr1\t12\tC\tT\t1\n")
            v = ic.load_donor_variants(d, "S")
        self.assertEqual(set(v), {"chr1:1:A>G", "chr1:9:G>A", "chr1:12:C>T"})  # indel and 0|0 dropped
        self.assertTrue(np.isnan(v["chr1:9:G>A"]))
        self.assertTrue(np.isnan(v["chr1:12:C>T"]))                             # no af column

    def test_af_table(self):
        import gzip
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "af.tsv.gz")
            with gzip.open(path, "wt") as f:
                f.write("chr1\t10\tA\tG\t0.2\n1\t9\tG\tA\t0.004\nchr1\t9\tG\tC\t0.3\nchr2\t5\tA\tAT\t0.1\n")
            self.assertEqual(ic.load_af_table(path), {"chr1:10:A>G": 0.2, "chr1:9:G>A": 0.004, "chr1:9:G>C": 0.3})
            af = ic.load_af_table(path, {"chr1:9:G>A", "chr1:11:A>C"}, chunksize=1)
        self.assertEqual(af, {"chr1:9:G>A": 0.004})
        v = ic.add_af({"chr1:9:G>A": 0.5, "chr1:11:A>C": 0.5}, af)
        self.assertEqual(v["chr1:9:G>A"], 0.004)
        self.assertTrue(np.isnan(v["chr1:11:A>C"]))                 # not in the frequency source: unknown_af

    def test_regions(self):
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "A.tsv"), "w") as f:
                f.write("CHM13#0#chr1\t9\tG\tA\t0|1\nCHM13#0#chr2\t3\tC\tT\t1|1\nCHM13#0#chr1\t4\tAT\tA\t0|1\n")
            with open(os.path.join(d, "B.tsv"), "w") as f:
                f.write("chr1\t9\tG\tC\t0|1\nchrX\t7\tA\tG\t1\n")
            r = ic.regions(d, ["NC_060925.1", "NC_060926.1"])       # the frequency VCF's names; no chrX there
            self.assertEqual(r.values.tolist(), [["NC_060925.1", 9], ["NC_060926.1", 3]])
            contigs = self.write_text(os.path.join(d, "contigs.txt"), "chr1\t1\nchrX\t2\n")
            out = os.path.join(d, "regions.tsv")
            ic.main(["regions", "--donor_variants_dir", d, "--contigs", contigs, "--samples", "B", "--out", out])
            with open(out) as f:
                self.assertEqual(f.read(), "chr1\t9\nchrX\t7\n")

    def test_vcf(self):
        v = ic.vcf_summary(self.sites(), self.variants())
        self.assertEqual(v.loc["a", "n_vcf_variants_carried"], 1)
        self.assertEqual(v.loc["a", "n_sites_not_in_vcf"], 1)
        self.assertEqual(v.loc["a", "variant_keys"], [("chr1:10:A>G", "rare")])
        self.assertEqual(ic.af_bin(0.02), "low_frequency")
        self.assertEqual(ic.af_bin(np.nan), "unknown_af")

    def test_per_sample_and_pool(self):
        tables = {"m": categorised([kept_read("a", "strong", read_length=500, read_mean_q=8.5),
                                    kept_read("b", "weak", read_length=300, read_mean_q=12),
                                    kept_read("c", "nonhuman")]),
                  "n": categorised([kept_read("a", "strong", read_length=500, read_mean_q=8.5)])}
        reads = ic.attach(ic.leaked("S", tables, [7, 8, 9, 10], [140]), self.sites(), self.variants())
        per = pd.DataFrame(ic.per_sample_rows(reads))
        r = per[(per["band_type"] == "all") & (per["category_set"] == "possible_human")].set_index("method")
        self.assertEqual(r.loc["m", "n_reads"], 2)
        self.assertEqual(r.loc["m", "human_bases"], 800)
        self.assertEqual(r.loc["m", "bases_compared"], 770)
        self.assertEqual(r.loc["m", "donor_sites"], 3)
        self.assertEqual(r.loc["m", "distinct_donor_sites"], 2)        # chr1:10 is in both reads
        self.assertEqual(r.loc["m", "distinct_variants_carried"], 1)
        self.assertEqual(r.loc["m", "distinct_variants_rare"], 1)
        self.assertEqual(r.loc["m", "n_reads_carrying_vcf_variant"], 2)
        self.assertEqual(r.loc["any", "n_reads"], 2)
        q = per[(per["band_type"] == "quality") & (per["method"] == "m")
                & (per["category_set"] == "possible_human")].set_index("band")
        self.assertEqual(q.loc["q8-9", "distinct_donor_sites"], 2)
        pooled = ic.pool(per.assign(sample="S"), {"S": "first_1"})
        self.assertEqual(set(pooled["group"]), {"all", "first_1"})

    def test_no_site_data(self):
        tables = {"m": categorised([kept_read("a", "strong")])}
        reads = ic.attach(ic.leaked("S", tables, [7], [140]), None, None)
        row = ic.summarise(reads)
        self.assertEqual(row["n_reads"], 1)
        self.assertTrue(np.isnan(row["distinct_donor_sites"]))
        self.assertTrue(np.isnan(row["distinct_variants_carried"]))


class TestCommandLine(unittest.TestCase):
    """The scripts end to end on a made-up two-sample HPRC folder and a one-sample Hall folder."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.hprc, self.hall = os.path.join(d, "hprc"), os.path.join(d, "hall")
        for s in ("S1", "S2"):
            charon, unc = uncalled_tables()
            raw = pd.DataFrame([charon_row(f"l{i}", "uncalled", 3) for i in range(6)]
                               + [charon_row(f"g{i}", "uncalled", 1, compression=0.1, mu=0.1) for i in range(4)]
                               + [charon_row("m", "microbial", 20), charon_row("k", "microbial", 8),
                                  charon_row("x", "human", 20, p_micro=0.1)])
            write(raw, f"{self.hprc}/{s}/{s}_charon_scores.csv.gz")
            write(unc, f"{self.hprc}/{s}/{s}_charon_uncalled.csv.gz")
            write(pd.DataFrame([kept_read("m", "nonhuman", annot_class=""),
                                kept_read("k", "strong", annot_class="satellite", nonhuman_bitscore=100,
                                          nonhuman_acc="NZ_1", nonhuman_name="E. coli", nonhuman_taxid=562)]),
                  f"{self.hprc}/{s}/{s}_charon_leaks.csv.gz")
            write(pd.DataFrame([kept_read("l0", "strong", annot_class="unique"), kept_read("x", "weak"),
                                kept_read("k", "strong", nonhuman_bitscore=100, nonhuman_acc="NZ_1",
                                          nonhuman_name="E. coli", nonhuman_taxid=562)]),
                  f"{self.hprc}/{s}/{s}_deacon_leaks.csv.gz")
            for m in ("charon", "deacon"):
                write(pd.DataFrame({"read_id": raw["read_id"], "status": raw["status"],
                                    "classification": raw["classification"], "read_length": 1000,
                                    "read_mean_q": 12.0, "passes_filter": True}),
                      f"{self.hprc}/{s}/{s}_{m}_calls.csv.gz")
            write(pd.DataFrame({"read_id": ["k"], "sample_id": s, "kept_by": "charon,deacon", "donor_hap": "hap1",
                                "n_compared_t2t": [900], "n_ref_diff_t2t": [3], "n_donor_sites_t2t": [1],
                                "donor_sites_t2t": ["NC_060925.1:5:A>G"]}), f"{self.hprc}/{s}/{s}_donor_sites.csv.gz")
            os.makedirs(os.path.join(d, "variants"), exist_ok=True)
            with open(os.path.join(d, "variants", f"{s}.tsv"), "w") as f:
                f.write("CHM13#0#chr1\t5\tA\tG\t0|1\n")
        self.variants = os.path.join(d, "variants")
        self.af = os.path.join(d, "af.tsv")
        with open(self.af, "w") as f:
            f.write("chr1\t5\tA\tG\t0.001\n")
        hall = [charon_row("m1", "microbial", 20), charon_row("m2", "uncalled", 4), charon_row("h1", "human", 20,
                                                                                               p_micro=0.1)]
        hall = pd.DataFrame(hall)
        write(hall, f"{self.hall}/H/H_charon_scores.csv.gz")
        write(hall[["read_id", "status", "classification", "read_length", "read_mean_q", "passes_filter"]],
              f"{self.hall}/H/H_charon_calls.csv.gz")
        write(pd.DataFrame({"read_id": ["m1", "m2", "h1"], "status": "C",
                            "classification": ["microbial", "microbial", "microbial"], "read_length": 1000,
                            "read_mean_q": 12.0, "passes_filter": True}), f"{self.hall}/H/H_deacon_calls.csv.gz")
        self.truth = os.path.join(d, "truth.tsv")
        with open(self.truth, "w") as f:
            f.write("m1\tE_coli\nm2\tE_coli\nh1\thuman\n")
        self.results = os.path.join(d, "results")

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self, name, *args):
        env = dict(os.environ, PYTHONWARNINGS="error::FutureWarning")
        p = subprocess.run([sys.executable, os.path.join(ANALYSIS, name), *args], capture_output=True, text=True,
                           env=env)
        self.assertEqual(p.returncode, 0, p.stderr[-3000:])
        return p

    def test_charon_scores(self):
        out = os.path.join(self.results, "cs")
        self.run_script("charon_scores.py", "--hprc_outdir", self.hprc, "--hall_outdir", self.hall, "--truth_tsv",
                        self.truth, "--methods", "charon", "deacon", "--first_group_size", "1", "--thresholds", "0",
                        "2", "7", "10", "--results", out)
        for name in ("scores_by_category.tsv", "comparator_reads_charon_call.tsv", "score_calibration.tsv",
                     "uncalled_categories.tsv", "hall_recall_curve.tsv", "hprc_leak_curve.tsv",
                     "hprc_comparator_leaks.tsv", "matched_recall.tsv", "charon_scores_reads.tsv.gz"):
            self.assertTrue(os.path.exists(os.path.join(out, name)), name)
        m = pd.read_csv(os.path.join(out, "matched_recall.tsv"), sep="\t")
        self.assertEqual(set(m["hprc_group"]), {"all", "first_1", "later_1"})
        self.assertEqual(set(m["guard"]), {"held", "released"})
        # deacon releases both microbial reads (recall 1): Charon needs threshold 2 (m2 has confidence 4)
        self.assertEqual(set(m["matched_threshold"]), {2})
        curve = pd.read_csv(os.path.join(out, "hprc_leak_curve.tsv"), sep="\t")
        self.assertEqual(set(curve["guard"]), {"held", "released"})
        cc = pd.read_csv(os.path.join(out, "comparator_reads_charon_call.tsv"), sep="\t")
        r = cc[(cc["sample"] == "all") & (cc["category"] == "weak_human") & (cc["charon_call"] == "human")]
        self.assertEqual(r["n_reads"].iloc[0], 2)

    def test_five_categories_bands_groups(self):
        out = os.path.join(self.results, "fc")
        self.run_script("five_categories.py", "--outdir", self.hprc, "--methods", "charon", "deacon",
                        "--first_group_size", "1", "--results", out)
        p = pd.read_csv(os.path.join(out, "categories_pooled.tsv"), sep="\t")
        self.assertEqual(set(p["group"]), {"all", "first_1", "later_1"})
        b = pd.read_csv(os.path.join(out, "categories_by_band_pooled.tsv"), sep="\t")
        self.assertEqual(set(b["band_type"]), {"quality", "length"})

    def test_other_scripts(self):
        self.run_script("hall_fate.py", "--outdir", self.hall, "--methods", "charon", "deacon", "--truth_tsv",
                        self.truth, "--results", os.path.join(self.results, "hf"))
        f = pd.read_csv(os.path.join(self.results, "hf", "hall_fate.tsv"), sep="\t")
        r = f[(f["method"] == "charon") & (f["truth_class"] == "microbial")].set_index("fate")
        self.assertEqual((r.loc["released", "n_reads"], r.loc["uncalled", "n_reads"]), (1, 1))
        self.run_script("leak_references.py", "--outdir", self.hprc, "--methods", "charon", "deacon",
                        "--results", os.path.join(self.results, "lr"))
        self.run_script("annotation_enrichment.py", "--outdir", self.hprc, "--methods", "charon", "deacon",
                        "--results", os.path.join(self.results, "ae"))
        self.run_script("identifying_content.py", "--outdir", self.hprc, "--methods", "charon", "deacon",
                        "--donor_variants_dir", self.variants, "--af_table", self.af, "--first_group_size", "1",
                        "--results", os.path.join(self.results, "ic"))
        ident = pd.read_csv(os.path.join(self.results, "ic", "identifying_pooled.tsv"), sep="\t")
        r = ident[(ident["group"] == "all") & (ident["method"] == "charon") & (ident["band_type"] == "all")
                  & (ident["category_set"] == "confirmed_human")]
        self.assertEqual(r["distinct_donor_sites"].iloc[0], 2)   # one per sample (each its own donor), summed
        self.assertEqual(r["distinct_variants_rare"].iloc[0], 2)
        self.assertEqual(r["af_source"].iloc[0], ic.AF_SOURCE)
