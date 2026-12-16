# `five_categories.py`: five categories, disagreement table, leak overlap

Every read a method kept (called microbial; for Charon, status C and microbial) is put into one category from its
minimap2 mapping and its BLAST search. The category describes the read, not the method, so a read kept by two methods
has the same category in both. The rules are the "Binning rule: five categories" table of the paper plan (all rows
decided 2026-12-07/08).

## Rules

Mapping state (the pipeline's `map_state`): M1 `human_good` (passes tier 2: MAPQ >= 10, aligned proportion >= 0.5), M2
`human_weak` (a human alignment failing tier 2), M3 `non_human` (EBV, fungi, Mycoplasma or any contig not in
`--ref_bed`), M4 `unmapped`, M5 `both` (a human and a non-human alignment; `human_aln_good` says whether the human one
passes tier 2, and a human secondary, MAPQ 0, never does). An empty `map_state` (a read that was not mapped) is
`not_assessed` with `rule` and `not_assessed_reason` `not_mapped`.

BLAST state (`blast_state`, written per read): B0 not searched or failed; B1 no hit; B2 human hit only, passing
coverage and identity; B3 human hit only, below them; B4/B5/B6 both, human >= R x non-human / within R / non-human
>= R x human; B7 non-human hits only. R = `--bitscore_ratio`.

"Strong test" = the pipeline's `blast_human_specific` (tier 4's BLAST test: a human hit passing `--blast_min_cov` and
`--blast_min_pident`, i.e. `blast_human_pass`, the read compared with non-human sequence, and no non-human hit or human
bitscore >= R x non-human). The run's own flags are used, so the thresholds are the run's; the script's
`--min_blast_cov`, `--min_blast_pident` and `--bitscore_ratio` are used only for tables without the flags (and R for
the B4-B6 labels). A read where those options would decide differently is marked `blast_tests_differ`, and the count
is printed. B2 vs B3 is `blast_human_pass`.

| Mapping | BLAST | Category | `rule` |
|---|---|---|---|
| M3 | not BLASTed (any) | strong_non_human | `M3:non_human_contig` |
| M1 | B0 | not_assessed | `M1:B0` |
| M1 | strong test passes (B2, B4) | strong_human | `M1:strong` |
| M1 | B7 | cannot_exclude | `M1:non_human_only` |
| M1 | non-human bitscore higher than human (B6, part of B5) | cannot_exclude | `M1:non_human_higher` |
| M1 | B1 | weak_human | `M1:no_hit` |
| M1 | human hit below coverage/identity (B3, or below with a lower non-human hit) | weak_human | `M1:human_below_thresholds` |
| M1 | human hit passes, ratio test fails (tier 3 not 4) | weak_human | `M1:ratio_failed` |
| M2, M4 | B0 | not_assessed | `M4:B0` |
| M2, M4 | B1 | cannot_exclude | `M4:no_hit` |
| M2, M4 | B7 | strong_non_human | `M4:non_human_only` |
| M2, M4 | strong test passes (B2, B4) | strong_human | `M4:strong` |
| M2, M4 | B3 | cannot_exclude | `M4:human_below_thresholds_only` |
| M2, M4 | both hits, non-human higher (B5, B6) | weak_non_human | `M4:non_human_higher` |
| M2, M4 | human hit at least as high as any non-human hit, strong test fails | weak_human | `M4:human_higher_not_strong` |
| M5 | any | by the M1 rows if its human alignment passes tier 2, else by the M2/M4 rows | as those rows |
| fails `--min_qual`/`--min_length`, not in the BLAST sample | any (except M3) | not_assessed (`not_assessed_reason` = filtered) | the rule it would have had |
| fails the filter, in the BLAST sample (`blast_sampled`) | any | its category, flagged `sampled`; counted in the extrapolation, not the main counts | as above |

Ties: equal human and non-human bitscores count for the human side (`HUMAN_WINS_TIES`): weak human for M2/M4, and not
"non-human higher" for M1. Any human hit, even one below the thresholds, keeps a read out of strong non-human.

## Outputs

| File | Contents |
|---|---|
| `categories_per_sample.tsv` | sample, method, category: `n_reads`, `per_million_reads` (per input read of the sample, the same denominator for every method), `bases` (sum of read length), `bases_per_gb` (per Gb of input); `human_aligned_bases` and `human_aligned_bases_per_gb` (the reads' bases aligned to human contigs, primary and supplementary, overlaps once: the paper's headline human bases per Gb); `blast_human_aligned_bases` and `_per_gb` (BLAST-only: reads with no human alignment and a passing human hit, coverage × length; kept apart); `n_guard_escape` (Charon). The aligned columns are empty for tables without them. Reads passing the filter; the filtered kept reads are the row `not_assessed_filtered`. Also `possible_human` (strong + weak + cannot exclude) and `confirmed_human` (strong). The denominators are also given for the passing reads (`n_input_reads_pass`, `input_bases_pass`). |
| `categories_pooled.tsv` | per group (`all`, and each group of `--sample_groups` / `--first_group_size`), method and category over samples: sums, rate per million with a 95% Wilson interval, bases per Gb, per-sample median and range |
| `aligned_bases_per_sample.tsv` | sample, method, `view` (`pass`: reads passing the filter; `all`: every kept read), `split` and `set` (`category`: each category, `possible_human`, `confirmed_human`; `leak_tier`: `tier1`-`tier4`, leak tier at least N, nested as the summary's counts, and `tier1a`): `n_reads`, `n_mapped` (reads with a `human_aligned_frac`; an unmapped read is 0, a read that was not mapped is left out), median, 5th and 95th percentile of `human_aligned_frac` (`frac_*`) and of `human_aligned_bases` (`bases_*`), `n_frac_gt_0.9` and `n_frac_lt_0.1` (the thresholds are on the fraction), the sum of `human_aligned_bases`, and the BLAST-only bases (`n_blast_human_bases`, sum, median) |
| `aligned_bases_pooled.tsv` | the same per group (`all` and each sample group) and method, from the reads of every sample together, with `n_samples` |
| `guard_escape_per_sample.tsv` | sample, method (Charon methods only: those with `guard_escape`, or `compression` and `microbial_unique_prop` to derive it with `--guard_compression` 0.25 and `--guard_unique_prop` 0.3; give 0.3 for pairs), `view`, category: `n_reads` released, `n_guard_escape`, `prop_guard_escape` (row `annot_class` = `all`), then one row per annotation class of the escapes' best human alignment (`satellite`, `simple_repeat`, `other_repeat`, `unique`; `not_annotated` without `--annotation`; `no_human_alignment`) |
| `guard_escape_pooled.tsv` | the same per group and method |
| `categories_by_band.tsv` | per sample, method, quality band (`--quality_bands`, default 7 8 9 10) and length band (`--length_bands`, default 70 140 500 1000), two separate stratifications, and category: every kept read, passing or not (filtered reads outside the BLAST sample are not_assessed) |
| `categories_by_band_pooled.tsv` | the same summed per group, with Wilson intervals |
| `combinations.tsv` | sample, method, view (`pass`, `filtered_sampled`, `filtered`), `map_state`, `blast_state`, `rule`, category: read counts. The separately reported counts are here: `M1:non_human_higher`, `M1:non_human_only`, and `map_state` = `both`. |
| `filtered_extrapolation.tsv` | filtered kept reads per stratum (`filter_stratum`: `q0-4`, `q4-7`, `q7+` × `len0-70`, `len70-140`, `len140+`, less the passing cell): the stratum's population (`stratum_size`: `n_reads` of the pipeline's `<sample>_<method>_strata.csv`, the kept reads that are BLAST queries; `population_from` says whether it came from there or from the per-read table) and the filtered reads outside it (`not_in_blast_population`, e.g. unmapped reads without `--blast_unmapped`, not extrapolated to), reads sampled and assessed, per category the count in the sample, the estimate for the stratum and a Wilson interval scaled to the stratum; stratum `non_human_contig` counted directly; stratum `all` the sum, with `lo`/`hi` (sum of the strata's Wilson bounds, conservative) and `lo_normal`/`hi_normal` (stratified normal approximation, finite population correction), and `unestimated_reads` (strata with no assessed sampled read) |
| `disagreements/<sample>_disagreements.tsv.gz` | see below |
| `leak_overlap_upset.tsv` | sample (and `all` pooled), category (`leaked` = any of the three leak categories, then each): one boolean column per method, `methods`, `n_methods`, `n_reads`. Only reads kept and passing the filter. |
| `leak_overlap_profiles.tsv` | the same split, for the reads leaked by every method (`all_methods`) and by one method only (`only_<method>`): n, median and quartiles of `read_length`, `read_mean_q`, `read_compression`, `read_gc` |
| `leak_overlap_reads.tsv.gz` | every leaked read: sample, one boolean per method, methods, category, profile |
| `category_reads.tsv.gz` | every kept read, per sample and method: `read_id`, `category`, `passes_filter`, `read_length`, `read_mean_q`, `read_compression` (gzip ratio, Charon's measure, for every method), `read_gc` (GC fraction, N ignored) and `compression` (Charon's own value, Charon methods only). For plots of the reads themselves, such as GC against complexity per category and method. `read_gc` is empty for runs before it was added to the pipeline. |

### Disagreement table

With `--truth_tsv` (read_id, label; `--human_labels` are human, the rest microbial) or `--truth_all_human` (HPRC).
One row per read of the sample (a read in at least one method's calls table) on which at least one method disagrees with
the truth: a human read kept, or a microbial read not kept (removed as human, unclassified, filtered or missing).
Chimeras and reads without a truth label are left out.

Columns: `read_id`, `sample`, `truth`, `truth_label`, `truth_curated` and `truth_curated_label` (`--truth_curated_tsv`),
`call_<method>` (kept, removed, unclassified, filtered, missing) and `disagrees_<method>`, then the read's `map_state`,
`blast_state`, `category`, `rule`, `not_assessed_reason`, `passes_filter`, `sampled`, `stratum`, `blast_tests_differ`;
the BLAST tests and best hits (`blast_human_pass`, `blast_human_specific`, `human_bitscore/qcov/pident/hit`,
`nonhuman_bitscore/qcov/pident/taxid/name/acc`); `read_length`, `read_mean_q`, `read_compression`, `read_gc`, `seq_length`,
`not_kept_by`; the best human and the best non-human minimap2 alignment
(`human_aln_ref/ref_name/pos/mapq/length/prop/identity/type`, `nonhuman_aln_*`, `human_aln_good`);
`category_conflict` (the sources give the read different categories, e.g. BLAST skipped for one method); and `notes`,
e.g.

    minimap2: human chr11:8650123 MAPQ 3, 210/480 bp (44%) aligned, 97% id, fails tier 2 [primary]; no non-human
    alignment | BLAST: no human hit; best non-human hit Escherichia coli 900 bits, 99% id, 95% cov (NZ_CP009072.1) |
    M4:non_human_only

The mapping and BLAST of a read come from the methods' `leaks` tables, then from the sample's truth check
(`<sample>_truth_check`, written when the samplesheet has a `truth` column: the reads with non-human truth that a method
did not keep, mapped and BLASTed under the same scope), whose `not_kept_by` is a column of the table. A read in neither
(no truth check, or a human-truth read no method kept, which agrees with the truth and has no row anyway) has category
`not_assessed` with `not_assessed_reason` = `no_per_read_record`. The truth labels come from `--truth_tsv` (the truth
check only covers the non-human side, so the human reads a method kept need it too).

## Columns read

All column names are in the `COLUMNS` dict at the top of the script (and `FALLBACKS`); they are the per-read columns of
the paper-blast-scope branch (its PR text, "Per-read columns"; `docs/details.md`, "Per-read columns for the five
categories"). For tables written before that branch the script falls back on older columns:

* `map_state`: from the primary alignment (`ref_name` EBV or non-human -> non_human; no alignment -> unmapped;
  MAPQ >= `--min_mapq` and `total_aligned_prop` >= `--min_aligned_prop` -> human_good; else human_weak). `both`
  cannot be seen, as those tables hold only the primary alignment.
* For `both` reads without `human_aln_good`: the `human_aln_mapq` and `human_aln_prop` cutoffs, else leak tier >= 2.
* `blast_human_pass`, `blast_human_specific`: computed with `--min_blast_cov`, `--min_blast_pident`, `--bitscore_ratio`
  as the pipeline does (a test checks that both give the same categories on a grid of hits).
* `passes_filter`: `read_mean_q` >= `--min_qual` (7) and `read_length` >= `--min_length` (140); with neither, every
  read passes.
* Stratum: `filter_stratum`, else `blast_stratum`, else computed from quality and length with the pipeline's names.
  Stratum populations: the strata table, else every filtered read of the stratum that is not non-human-only (which
  includes unmapped reads even if they were not BLAST queries).
* `human_hit`: else `human_accs` (all human hits; the first is shown in the notes).
* `human_aligned_bases`, `human_aligned_frac`, `blast_human_aligned_bases` (paper-aligned-bases branch): no fallback,
  as `total_aligned_prop` counts overlaps twice and non-human pieces; the aligned columns are left empty.
* `guard_escape`: else from Charon's `compression` and `microbial_unique_prop` with `--guard_compression` and
  `--guard_unique_prop`; empty for methods without them.
* Alignments (`human_aln_*`, `nonhuman_aln_*`): else the primary alignment, put on the human or the non-human side by
  its contig, with type primary.
* Denominators: `num_reads_<method>` from the summary, else the reads of the calls table. Bases:
  `num_bases_<method>` from the summary if a run ever writes it (none does yet), else the sum of `read_length` in the
  calls table, which misses reads absent from a method's output. The summary's `_pass` view is used only if its
  `eval_min_qual` and `eval_min_length` equal `--min_qual` and `--min_length`.
