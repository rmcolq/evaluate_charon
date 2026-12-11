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
| `identifying_content.py` | `identifying_per_sample.tsv`, `identifying_pooled.tsv`, `identifying_reads.tsv.gz` | Fig. 4c-d: human bases, donor-distinguishing sites (per read, distinct), graph-VCF donor variants carried split rare / low frequency / common, per method and band |

Shared code: `paper_common.py` (C1's column and file names, stratified estimate, loading), `bands_groups.py` (bands
and groups, also used by `five_categories.py`).

## Rules and decisions taken here (please check)
- **Release rule at a threshold t** (`charon_scores.py`): a read Charon called microbial is released if confidence
  >= t. Below the default threshold (`--charon_confidence`, 7), an uncalled read is also released if it was uncalled
  for low confidence, its more probable side is microbial (`p_microbial > p_human`, else `microbial_prop >
  human_prop`), and t <= confidence < default. Reads failing the filter are never released, for any method
  (`--no_filter` for Hall).
- **Two guard settings** (column `guard` in `hall_recall_curve.tsv`, `hprc_leak_curve.tsv`, `matched_recall.tsv`;
  `--guard_settings`): `held`, the guard keeps its reads at every threshold, so only the confidence threshold moves,
  as in Charon (at t = default this reproduces Charon's calls); `released`, the guard switched off, so a guard read
  whose more probable side is microbial is released when its confidence >= t, at any t, the default included.
  Comparing the two shows what the guard costs in microbial recall and saves in human reads.
- **Matched threshold:** the strictest threshold on the grid (`--thresholds`, default 0-50) whose Hall recall is at
  least the comparator's; `matched` False if none reaches it.
- **Uncalled reads:** only reads flagged as in the stratified sample count towards the estimate (reads BLASTed because
  another method kept them are not in it). Reads mapping to a non-human contig are counted exactly when the table
  holds every mapped uncalled read. Strata populations are `n_reads` of `<sample>_charon_uncalled_strata.csv` (BLAST
  candidates), else the candidates counted in the uncalled table; non-candidates are `not_in_blast_population`. Intervals: sums of per-stratum Wilson bounds (conservative), plus a normal approximation, as in
  `five_categories.py`'s extrapolation. Sampled reads whose BLAST failed are left out of the sample.
- **Uncalled reason:** the pipeline's column when present, else recomputed: guard if compression < 0.25 and
  microbial-unique share < 0.3 (`--guard_compression`, `--guard_microbial_unique`; the guard is not final).
- **Calibration** for the uncalled sample uses stratum weights; its intervals are unweighted Wilson (approximate).
- **Bands** count every kept read, passing or not: a filtered read outside the BLAST sample is `not_assessed`, so the
  bands below the cutoff show the sample only (`filtered_extrapolation.tsv` scales it).
- **Identifying content:** pooled "distinct sites" is the sum of the per-sample distinct counts (each sample is its own
  donor). Biallelic SNVs only for the VCF route; a donor variant is one whose genotype contains allele 1.
- **Annotation class:** the pipeline's `annot_class`; a human-aligned read with an empty class is `unannotated` and
  left out of the fractions; T2T-unmapped reads are their own bar.

## Columns of paper-scores-pipeline (C1, interface fixed 2026-12-11)
All in `paper_common.SCORE_COLUMNS`, `SCORE_FALLBACKS`, `FILES` and `identifying_content.SITE_COLUMNS`. The full
list is in C1's note, `charon_docs/notes/paper-scores-pipeline_columns.md`.
- `<sample>_charon_scores`: every Charon read (C, U, F). Read here: `status`, `call` (human / microbial /
  unclassified / filtered), `confidence`, `compression`, `p_<cat>`, `<cat>_prop`, `<cat>_unique_prop`,
  `uncalled_reason` (guard / low_confidence), `confidence_band`, `read_length`, `read_mean_q`, `passes_filter`.
  Older runs: the calls or leaks table, with `classification`; host-only names (`p_host`, ...) are accepted.
- `<sample>_charon_uncalled`: every U read, with the scores, A's mapping and BLAST columns, `uncalled_stratum`
  (`<band>_<reason>`, empty when failing the filter) and `annot_*`. The BLAST sample is marked by `blast_sampled`.
  `<sample>_charon_uncalled_strata.csv`: `n_reads` is the stratum's population (passing BLAST candidates: a human or
  `both` alignment, or unmapped with `--blast_unmapped`); non-human-only reads are counted exactly here, other
  non-candidates (unmapped without `--blast_unmapped`) are reported as `not_in_blast_population`.
- `annot_class` (satellite, simple_repeat, other_repeat, unique; empty without a human alignment or without annotation
  inputs) in the leaks tables; `human_aln_length` for aligned bases; the background
  `<outdir>/annotation/annotation_background.tsv` (class, bases, fraction), used by default.
- `<sample>_donor_sites`: one row per candidate read kept by any method: `n_compared_{t2t,grch38}`,
  `n_ref_diff_*`, `n_donor_sites_*`, `donor_sites_*` (`chr:pos:ref>alt;...`). Substitutions only.
- The graph-VCF join is done here: `--donor_variants_dir` holds `<sample>.tsv[.gz]` (no header: chrom, pos, ref,
  alt, gt, af), the donor's biallelic SNVs. Read GRCh38 donor sites are matched by `chrom:pos:ref>alt` (contig
  prefixes `GRCh38#0#` and `GRCh38.` are dropped). Making those tables (on ohta/kimura), per donor, e.g.:

      bcftools view -s HG00099 -m2 -M2 -v snps hprc-v2.1-mc-grch38.vcf.gz -Ou \
        | bcftools view -i 'GT="alt"' -Ou \
        | bcftools annotate -a gnomad.genomes.sites.vcf.gz -c INFO/AF -Ou \
        | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t%INFO/AF\n' | gzip > donor_variants/HG00099.tsv.gz

  (The gnomAD annotation needs matching contig names; without it, use `.` for af and every variant is `unknown_af`.)
  Only reads that differ from GRCh38 are seen, so "reads overlapping a donor variant but carrying the reference
  allele" cannot be counted from substitution lists; reported instead: GRCh38 donor sites in and not in the VCF.
- Methods default to charon, deacon, deacon_sensitive, nohuman and the extra `nohuman_r2` (missing tables are
  skipped).
