# Paper analyses: Charon's scores, uncalled reads, Hall fates, references, annotation, identifying content

Branch `paper-scores-analysis` (C2). Each script reads the pipeline's per-read tables, puts the reads in the five
categories with `five_categories.assign_categories`, and writes TSVs for one figure panel. Every pooled output is
given for all samples (`all`) and for each sample group: `--first_group_size 10` (the first 10 HPRC samples, on
which the low-complexity guard was tuned, against the later 20, the clean test) or `--sample_groups` (TSV
`sample<TAB>group`).

| Script | Output | Feeds |
|---|---|---|
| `charon_scores.py` | `scores_by_category.tsv` | Fig. 2c left: Charon's scores by category for its kept reads (and the uncalled sample) |
| | `comparator_reads_charon_call.tsv` | Fig. 2c right: Charon's call (human / microbial / uncalled guard / uncalled low confidence / filtered / missing) and scores for reads each comparator kept, by category |
| | `score_calibration.tsv` | Fig. 2c / ED: category fraction by confidence bin (Charon kept; uncalled sample weighted; any method kept) |
| | `uncalled_categories.tsv` | Result 2 / ED: categories of Charon's uncalled reads, extrapolated by stratum with intervals, guard vs low confidence |
| | `hall_recall_curve.tsv` | Fig. 2d x axis, Fig. 5a: Charon's Hall microbial recall per threshold; comparators as points |
| | `hprc_leak_curve.tsv`, `hprc_comparator_leaks.tsv` | Fig. 2d y axis: HPRC possible / confirmed human per million per threshold; comparators as points |
| | `matched_recall.tsv` | Fig. 2d, ED table: per comparator, the Charon threshold with the same Hall recall and both methods' HPRC leaks there |
| | `charon_scores_reads.tsv.gz` | per-read data behind Fig. 2 |
| `five_categories.py` (extended) | `categories_by_band.tsv`, `categories_by_band_pooled.tsv` | Fig. 4a, ED4: categories per quality band and per length band |
| | `categories_pooled.tsv` (now with `group`) | Fig. 1, ED: first 10 vs later 20 |
| `hall_fate.py` | `hall_fate.tsv` | Fig. 5b: Hall true microbial reads released / uncalled / filtered / called human / missing |
| | `hall_fate_by_band.tsv` | Fig. 4b: the filter's microbial cost per band |
| `leak_references.py` | `leak_microbial_refs.tsv`, `leak_microbial_refs_reads.tsv.gz` | Fig. 3d, ED7: microbial reference (BLAST) behind released confirmed / possible human reads |
| `annotation_enrichment.py` | `annotation_enrichment.tsv`, `annotation_background.tsv` | Fig. 3b: possible-human reads by T2T annotation class vs genome background; T2T-unmapped bar |
| `identifying_content.py` | `identifying_per_sample.tsv`, `identifying_pooled.tsv`, `identifying_reads.tsv.gz` | Fig. 4c-d: human bases, donor-distinguishing sites (per read, distinct), donor variants carried split rare / low frequency / common, per method and band |

Shared code: `paper_common.py` (C1's column and file names, stratified estimate, loading), `bands_groups.py` (bands
and groups, also used by `five_categories.py`).

## Rules and decisions taken here (please check)
- **Release rule at a threshold t** (`charon_scores.py`): a read Charon called microbial is released if confidence
  >= t. Below the default threshold (`--charon_confidence`, 7), an uncalled read is also released if it was uncalled
  for low confidence, its more probable side is microbial (`p_microbial > p_human`, else `microbial_prop >
  human_prop`), and t <= confidence < default. Guard reads stay held back at every threshold (`--release_guard` to
  change). At t = default this reproduces Charon's calls. Reads failing the filter are never released, for any
  method (`--no_filter` for Hall).
- **Matched threshold:** the strictest threshold on the grid (`--thresholds`, default 0-50) whose Hall recall is at
  least the comparator's; `matched` False if none reaches it.
- **Uncalled reads:** only reads flagged as in the stratified sample count towards the estimate (reads BLASTed because
  another method kept them are not in it). Reads mapping to a non-human contig are counted exactly when the table
  holds every mapped uncalled read, and taken out of the populations. Strata populations come from
  `<sample>_charon_uncalled_strata.csv` (n_reads, assumed to include non-human-contig reads), else from the scores
  table. Intervals: sums of per-stratum Wilson bounds (conservative), plus a normal approximation, as in
  `five_categories.py`'s extrapolation. Sampled reads whose BLAST failed are left out of the sample.
- **Uncalled reason:** the pipeline's column when present, else recomputed: guard if compression < 0.25 and
  microbial-unique share < 0.3 (`--guard_compression`, `--guard_microbial_unique`; the guard is not final).
- **Calibration** for the uncalled sample uses stratum weights; its intervals are unweighted Wilson (approximate).
- **Bands** count every kept read, passing or not: a filtered read outside the BLAST sample is `not_assessed`, so the
  bands below the cutoff show the sample only (`filtered_extrapolation.tsv` scales it).
- **Identifying content:** pooled "distinct sites" is the sum of the per-sample distinct counts (each sample is its own
  donor). Biallelic SNVs only for the VCF route; a donor variant is one whose genotype contains allele 1.
- **Annotation class:** a mapped read with an empty class is `unique`; overlapping annotations in the background go to
  satellite, then simple repeat, then other repeat.

## Columns assumed from paper-scores-pipeline (C1), all in `paper_common.SCORE_COLUMNS`, `FILES`, and in
`identifying_content.SITE_COLUMNS` / `VCF_COLUMNS`
- `<sample>_charon_scores` (else `_calls`, else `_leaks`): `read_id`, `status`, `classification`, `confidence`,
  `compression`, `p_human`, `p_microbial`, `human_prop`, `microbial_prop`, `human_unique_prop`,
  `microbial_unique_prop`, `uncalled_reason` (guard / low_confidence), `read_length`, `read_mean_q`, `passes_filter`.
  Host-only names (`p_host`, `p_non_host`, ...) are accepted.
- `<sample>_charon_uncalled`: the uncalled reads passing the filter with branch A's mapping and BLAST columns, plus
  `uncalled_sampled` (else `blast_sampled`) and `uncalled_stratum` (else `blast_stratum`; else computed as
  `conf<lo>-<hi>_<reason>` from `--uncalled_confidence_bands`, default 2 4 7); `<sample>_charon_uncalled_strata.csv`
  with `stratum`, `n_reads`.
- `human_aln_class` in the leaks tables: annotation class of the best human alignment (raw RepeatMasker / censat names
  are mapped by `annotation_enrichment.classify`). Genome background: `--background_tsv` or `--annotation_bed` +
  `--genome_fai`. `human_aln_length` for aligned bases.
- `<sample>_donor_sites`: `read_id`, `ref_contig`, `ref_pos`, `ref_base`, `read_base`, `donor_hap1_base`,
  `donor_hap2_base` (or `donor_distinguishing`), one row per read position differing from the reference.
- `<sample>_donor_vcf_alleles`: `read_id`, `chrom`, `pos`, `ref`, `alt`, `read_allele`, `donor_gt`, `af` (GRCh38,
  graph VCF genotypes, gnomAD/1000G frequency).
