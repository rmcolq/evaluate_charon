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
- `<sample>_donor_sites`: one row per candidate read kept by any method: `n_compared_t2t`, `n_ref_diff_t2t`,
  `n_donor_sites_t2t`, `donor_sites_t2t` (`chr:pos:ref>alt;...`, T2T-CHM13 coordinates; the contig is the mapping
  reference's RefSeq accession, e.g. `NC_060925.1`). Substitutions only. There is no GRCh38 alignment.
- The population context is joined here, all in CHM13 coordinates. `--donor_variants_dir` holds `<sample>.tsv[.gz]`
  (no header: chrom, pos, ref, alt, gt[, af]), the donor's SNVs from the HPRC release 2 Minigraph-Cactus v2.1 CHM13
  VCF; `--af_table` (chrom, pos, ref, alt, af) holds their population allele frequencies, from the source named by
  `--af_source` (default `1000G_CHM13v2.0_unrelated_2504`, written to the `af_source` column). Contig names are
  compared as chr1..chr22, chrX, chrY, chrM: RefSeq (`NC_060925.1`) and GenBank (`CP068277.2`) accessions, PanSN
  (`CHM13#0#chr1`), `CHM13.chr1` and bare (`1`, `MT`) names all map to that, so the three sources need not agree.
  A donor variant missing from the frequency source is `unknown_af`. Making the tables on ohta/kimura (bcftools
  and htslib's tabix):

  ```bash
  # 1. The donors' SNVs, from the HPRC release 2 MC v2.1 CHM13 VCF (the wave VCF: 2.5 GB + 2.3 MB index)
  HPRC=https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-chm13
  VCF=hprc-v2.1-mc-chm13.wave.vcf.gz
  wget -c $HPRC/$VCF $HPRC/$VCF.tbi
  bcftools view -h $VCF | grep -m3 '^##contig'      # any CHM13 naming is accepted
  bcftools query -l $VCF | head                      # the donors' ids, as in --donor_assemblies
  mkdir -p donor_variants
  for D in $(tail -n +2 donor_assemblies.csv | cut -d, -f1); do
    bcftools view -s $D -a -Ou $VCF \
      | bcftools norm -m -any -Ou \
      | bcftools view -v snps -Ou \
      | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n' | gzip > donor_variants/$D.tsv.gz
  done

  # 2. Their frequencies, from 1000 Genomes on CHM13v2.0 (2504 unrelated samples, per-superpopulation counts;
  #    24 VCFs, about 10 GB)
  KG=https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/unrelated_samples_2504/allele_freq
  mkdir -p kg
  for c in $(seq 1 22) X Y; do
    F=1KGP.CHM13v2.0.chr$c.recalibrated.snp_indel.pass.withafinfo.vcf.gz
    wget -c -P kg $KG/$F $KG/$F.tbi
  done
  bcftools view -h kg/1KGP.CHM13v2.0.chr21.recalibrated.snp_indel.pass.withafinfo.vcf.gz \
    | grep -E '^##INFO=<ID=A[CN]_' | head -20        # expect AC_<superpop>_unrel (Number=A) and AN_<superpop>_unrel
  for f in kg/*.withafinfo.vcf.gz; do tabix -l $f; done | sort -u > kg_contigs.txt
  analysis/identifying_content.py regions --donor_variants_dir donor_variants --contigs kg_contigs.txt --out kg_regions.tsv
  # global AF = summed AC / summed AN over the five superpopulations (adjust the labels to the header above)
  FMT='%CHROM\t%POS\t%REF\t%ALT'
  for p in AFR AMR EAS EUR SAS; do FMT="$FMT\t%INFO/AC_${p}_unrel\t%INFO/AN_${p}_unrel"; done
  for f in kg/*.withafinfo.vcf.gz; do
    bcftools view -R kg_regions.tsv -v snps -Ou $f | bcftools norm -m -any -Ou | bcftools query -f "$FMT\n"
  done | awk -F'\t' -v OFS='\t' '{ac = 0; an = 0; for (i = 5; i < NF; i += 2) { if ($i != ".") ac += $i;
           if ($(i + 1) != ".") an += $(i + 1) } print $1, $2, $3, $4, (an > 0 ? ac / an : ".") }' \
    | gzip > af_1000g.tsv.gz

  # 2'. Or gnomAD v3.1.2 lifted to CHM13 (Ensembl rapid release; one 43 GB VCF + 2.7 MB index; download it first:
  #     bcftools -R over https with millions of positions would be very slow)
  wget -c https://ftp.ensembl.org/pub/rapid-release/species/Homo_sapiens/GCA_009914755.4/ensembl/variation/2022_10/vcf/Homo_sapiens-GCA_009914755.4-2022_10-gnomad.vcf.gz https://ftp.ensembl.org/pub/rapid-release/species/Homo_sapiens/GCA_009914755.4/ensembl/variation/2022_10/vcf/Homo_sapiens-GCA_009914755.4-2022_10-gnomad.vcf.gz.tbi
  GN=Homo_sapiens-GCA_009914755.4-2022_10-gnomad.vcf.gz
  bcftools view -h $GN | grep '^##INFO' | head      # the allele-frequency tag: AF is assumed below
  tabix -l $GN > gnomad_contigs.txt
  analysis/identifying_content.py regions --donor_variants_dir donor_variants --contigs gnomad_contigs.txt --out gnomad_regions.tsv
  bcftools view -R gnomad_regions.tsv -v snps -Ou $GN | bcftools norm -m -any -Ou \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\n' | gzip > af_gnomad.tsv.gz

  # 3. The analysis
  analysis/identifying_content.py --outdir out_hprc --donor_variants_dir donor_variants --af_table af_1000g.tsv.gz \
    --first_group_size 10 --results results/identifying_content
  #   gnomAD instead: --af_table af_gnomad.tsv.gz --af_source gnomAD_v3.1.2_CHM13_liftover
  ```

  Only reads that differ from T2T are seen, so "reads overlapping a donor variant but carrying the reference allele"
  cannot be counted from substitution lists; reported instead: donor sites in the VCF (`n_vcf_variants_carried`) and
  not in it (`sites_not_in_vcf`).
- Methods default to charon, deacon, deacon_sensitive, nohuman and the extra `nohuman_r2` (missing tables are
  skipped).
