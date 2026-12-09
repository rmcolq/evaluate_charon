# `five_categories.py`: five categories, disagreement table, leak overlap

Every read a method kept (called microbial; for Charon, status C and microbial) is put into one category from its
minimap2 mapping and its BLAST search. The category describes the read, not the method, so a read kept by two methods
has the same category in both. The rules are the "Binning rule: five categories" table of the paper plan (all rows
decided 2026-12-07/08).

## Rules

Mapping state (`map_state`): M1 `human_good` (passes tier 2: MAPQ >= 10, aligned proportion >= 0.5), M2 `human_weak`
(a human alignment failing tier 2), M3 `non_human` (EBV, fungi, Mycoplasma or any contig not in `--ref_bed`),
M4 `unmapped`, M5 `both` (a human and a non-human alignment).

BLAST state (`blast_state`, written per read): B0 not searched or failed; B1 no hit; B2 human hit only, passing
coverage and identity; B3 human hit only, below them; B4/B5/B6 both, human >= R x non-human / within R / non-human
>= R x human; B7 non-human hits only. R = `--bitscore_ratio`.

"Strong test" = human hit passing `--min_blast_cov` and `--min_blast_pident`, the read compared with non-human sequence
(`blast_nonhuman_run`), and no non-human hit or human bitscore >= R x non-human (the leak tier 4 test).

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
| `categories_per_sample.tsv` | sample, method, category: `n_reads`, `per_million_reads` (per input read of the sample, the same denominator for every method), `bases` (sum of read length), `bases_per_gb` (per Gb of input). Reads passing the filter; the filtered kept reads are the row `not_assessed_filtered`. Also `possible_human` (strong + weak + cannot exclude) and `confirmed_human` (strong). The denominators are also given for the passing reads (`n_input_reads_pass`, `input_bases_pass`). |
| `categories_pooled.tsv` | per method and category over samples: sums, rate per million with a 95% Wilson interval, bases per Gb, per-sample median and range |
| `combinations.tsv` | sample, method, view (`pass`, `filtered_sampled`, `filtered`), `map_state`, `blast_state`, `rule`, category: read counts. The separately reported counts are here: `M1:non_human_higher`, `M1:non_human_only`, and `map_state` = `both`. |
| `filtered_extrapolation.tsv` | filtered kept reads per stratum: stratum size, reads sampled and assessed, per category the count in the sample, the estimate for the stratum and a Wilson interval scaled to the stratum; stratum `non_human_contig` counted directly; stratum `all` the sum, with `lo`/`hi` (sum of the strata's Wilson bounds, conservative) and `lo_normal`/`hi_normal` (stratified normal approximation, finite population correction), and `unestimated_reads` (strata with no assessed sampled read) |
| `disagreements/<sample>_disagreements.tsv.gz` | see below |
| `leak_overlap_upset.tsv` | sample (and `all` pooled), category (`leaked` = any of the three leak categories, then each): one boolean column per method, `methods`, `n_methods`, `n_reads`. Only reads kept and passing the filter. |
| `leak_overlap_profiles.tsv` | the same split, for the reads leaked by every method (`all_methods`) and by one method only (`only_<method>`): n, median and quartiles of `read_length`, `read_mean_q`, `read_compression` |
| `leak_overlap_reads.tsv.gz` | every leaked read: sample, one boolean per method, methods, category, profile |

### Disagreement table

With `--truth_tsv` (read_id, label; `--human_labels` are human, the rest microbial) or `--truth_all_human` (HPRC).
One row per read of the sample (a read in at least one method's calls table) on which at least one method disagrees with
the truth: a human read kept, or a microbial read not kept (removed as human, unclassified, filtered or missing).
Chimeras and reads without a truth label are left out.

Columns: `read_id`, `sample`, `truth`, `truth_label`, `truth_curated` and `truth_curated_label` (`--truth_curated_tsv`),
`call_<method>` (kept, removed, unclassified, filtered, missing) and `disagrees_<method>`, then the read's `map_state`,
`blast_state`, `category`, `rule`, `not_assessed_reason`, `passes_filter`, `sampled`; the best human and non-human BLAST
hit (`human_bitscore/qcov/pident/subject`, `nonhuman_bitscore/qcov/pident/taxid/name/subject`); `read_length`,
`read_mean_q`, `read_compression`; the best human and the best non-human minimap2 alignment
(`human_aln_ref/pos/mapq/length/prop/identity/tier2`, `nonhuman_aln_*`, `primary_aln`); `category_conflict` (the
methods' tables give the read different categories, e.g. BLAST skipped for one method); and `notes`, e.g.

    minimap2: human chr11:8650123 MAPQ 3, 210/480 bp (44%) aligned, 97% id, fails tier 2 [primary]; no non-human
    alignment | BLAST: no human hit; best non-human hit Escherichia coli 900 bits, 99% id, 95% cov | M4:non_human_only

The mapping and BLAST of a read come from the per-read tables of `--per_read_kinds` (default `leaks`: the reads a
method kept). A read no method kept (a microbial read every method removed) has no record there: its category is
`not_assessed` with `not_assessed_reason` = `no_per_read_record`, unless the pipeline writes such reads to a per-read
table and that table's kind is added (e.g. `--per_read_kinds leaks full`).

## Columns read, and what is assumed

All column names are in the `COLUMNS` dict at the top of the script; change them there if the pipeline names differ.
The columns marked (A) there are expected from the paper-blast-scope branch (its item 5). Until a run has them:

* `map_state`: derived from the primary alignment (`ref_name` EBV or non-human -> non_human; no alignment -> unmapped;
  MAPQ >= `--min_mapq` and `total_aligned_prop` >= `--min_aligned_prop` -> human_good; else human_weak). `both`
  cannot be derived, as the tables hold only the primary alignment.
* For `both` reads: whether the human alignment passes tier 2 is `human_aln_tier2`, else the `human_aln_mapq` and
  `human_aln_prop` cutoffs, else leak tier >= 2.
* `passes_filter`: else `read_mean_q` >= `--min_qual` (7) and `read_length` >= `--min_length` (140); with neither,
  every read passes.
* `blast_sampled` and `blast_stratum`: else no read is sampled; the stratum is the cross of quality bands (<4, 4-7,
  7-10, 10+) and length bands (<70, 70-140, 140+).
* `blast_nonhuman_run`: else assumed true.
* Best human and non-human alignments (`human_aln_*`, `nonhuman_aln_*`, `primary_aln`): else the primary alignment is
  put on the human or the non-human side by its contig.
* `nonhuman_subject`: the accession of the best non-human hit, if the pipeline writes it; `human_subject` is the
  existing `human_accs` (the first is shown in the notes).
* Denominators: `num_reads_<method>` from the summary, else the reads of the calls table. Bases: `num_bases_<method>`
  from the summary if it exists (it does not yet), else the sum of `read_length` in the calls table, which misses
  reads absent from a method's output. The summary's `_pass` view is used only if its `eval_min_qual` and
  `eval_min_length` equal `--min_qual` and `--min_length`.
