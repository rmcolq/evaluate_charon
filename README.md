# evaluate_charon

A Nextflow pipeline that compares host (human) read removal tools: [Charon](https://github.com/rmcolq/charon), deacon and
nohuman. For each sample it records what each tool calls host and microbial, maps both sets to a human + microbial
reference to find mistakes, and confirms human reads left among the microbial calls ("leaks") with BLAST.

## Setup

1. **Software.** Nextflow 25.10 or later and a container engine (Docker, Singularity or Apptainer). The conda environment
   has Nextflow, Java and the Python packages for the analysis scripts:

   ```bash
   conda env create -f environment.yml
   conda activate evaluate_charon
   ```

   With `-profile conda` the pipeline's processes use this environment too, except Charon, which needs a container.

2. **Reference.** `--refs` is the human (T2T) + EBV + fungi + Mycoplasma reference used for mapping, with `--ref_bed`
   marking its human contigs (`resources/T2T_ref.bed`). By default it is `T2T_ref_plus_EBV_fungi_mycoplasma.fa.gz` from
   Zenodo ([10.5281/zenodo.24591756](https://doi.org/10.5281/zenodo.24591756), about 1 GB), downloaded once into
   `--store_dir`; give `--refs` a local path to use a copy you already have.

3. **Charon index.** Without `--db`, the pipeline gets a prebuilt index from Zenodo with `charon fetch`: the
   `--charon_index` size (`big`, the default, or `small`) for `--read_type`, and for `--charon_host_only` the big
   host-only index. `charon fetch` decompresses and md5-checks it, and it is kept in `<store_dir>/charon_indexes` for
   later runs. Without `--charon_index_record`, the latest version is fetched the first time and kept (under
   `charon_indexes/latest/`), so later runs reuse it even after a newer version appears; `--charon_index_record
   <record>` pins one, as the run scripts in `analysis/` do. The prebuilt
   indexes were built with Charon v1.1.7 (from charon-index-build v1.0.0) and are read by later versions; the default
   `--charon_container` is Charon v1.2.0 with seqkit added (`rmcolq/charon:v1.2.0-seqkit`, see
   `containers/charon_seqkit/`), and the pipeline needs v1.1.9 or later:

   | Read type | Zenodo record | Indexes |
   |---|---|---|
   | Nanopore | [10.5281/zenodo.24559698](https://doi.org/10.5281/zenodo.24559698) | `charon_big.nanopore.idx.gz`, `charon_big_host_only.nanopore.idx.gz`, `charon_small.nanopore.idx.gz` |
   | Illumina | [10.5281/zenodo.24531993](https://doi.org/10.5281/zenodo.24531993) | `charon_big.illumina.idx.gz`, `charon_big_host_only.illumina.idx.gz`, `charon_small.illumina.idx.gz` |

   To use your own index (built with `charon index`) or a copy you already have, give `--db` (and `--db_host_only`)
   its path, uncompressed. The deacon and nohuman indexes are downloaded by the pipeline on first use.

4. **BLAST database** (for leak confirmation). A local `core_nt` with the taxonomy files, for example:

   ```bash
   mkdir -p /db/blast && cd /db/blast
   update_blastdb.pl --decompress core_nt taxdb
   ```

   Without `--blast_db`, BLAST runs remotely at NCBI, which is slow and sends your reads to NCBI.

Any path option (`--refs`, `--db`) can also be a URL: it is downloaded once into `--store_dir`. So can the samplesheet's
reads with `--keep_downloads true`; otherwise they are staged in the work directory.

## Quick run

```bash
nextflow run main.nf -profile docker \
  --input samples.csv --read_type ont \
  --charon true --deacon true --nohuman true \
  --evaluate_host true --evaluate_microbial true \
  --blast_db /db/blast/core_nt --store_dir $PWD/store_dir --outdir results
```

`--input` is a samplesheet (CSV with a header), one row per sample. Other columns are allowed and ignored.

| Column | |
| --- | --- |
| `sample_id` | names the sample in all outputs |
| `fastq_1`, `fastq_2` | the reads: one FASTQ, or two for read pairs |
| `bam` | instead of FASTQ, a BAM or CRAM (converted to FASTQ; give `--cram_ref` for a CRAM without an embedded reference) |
| `paired` | `true` for a `bam` that holds read pairs (FASTQ pairs need no flag) |
| `shuffle` | `true` shuffles that sample's reads first |
| `truth` | optional per-read truth table (`read_id<TAB>label`); the reads with non-human truth that a method did not keep are mapped and BLASTed (the truth check, see [docs/details.md](docs/details.md)) |

```
sample_id,fastq_1,fastq_2,shuffle
my_sample,reads.fq.gz,,
my_pairs,reads_R1.fq.gz,reads_R2.fq.gz,
```

All samples of a run must be single-end or all paired. Paths can be local, `s3://` or URLs.

Main options:

| Option | Default | |
| --- | --- | --- |
| `--charon`, `--deacon`, `--deacon_sensitive`, `--nohuman`, `--charon_host_only` | `false` | the tools to compare |
| `--nohuman_r2` | `false` | nohuman again with its HPRC release 2 index, as the method `nohuman_r2` (donor-in-index test) |
| `--nohuman_db_version`, `--nohuman_r2_db_version` | `HPRC.r1`, `HPRC.r2` | nohuman index versions of `nohuman` and `nohuman_r2`, each downloaded the first time it is needed into `<store_dir>/nohuman/<version>/` and reused |
| `--nohuman_index`, `--nohuman_r2_index` | unset | an existing nohuman database to use instead (a path), which skips the download |
| `--read_type` | `ont` | `ont` or `illumina` (read pairs must be `illumina`) |
| `--charon_args` | | extra options for `charon dehost`, e.g. `"--confidence 10"` |
| `--evaluate_host`, `--evaluate_microbial` | `false` | map the host and microbial calls to find mistakes |
| `--host_eval_reads` | `250000` | with `--evaluate_host`, how many of each method's host reads are sampled and mapped. The rest are deleted in the method's own task rather than kept for the run (they are nearly a copy of the input, per method). Sampled with seqkit inside each method's container, which needs seqkit 2.14.0 for this |
| `--blast_db` | remote | BLAST database path without extensions |
| `--max_concurrent_samples` | `1` | samples in flight at once, to limit disk use. The per-step task limits follow it (one task per sample for BAM conversion, staging and nohuman; two for Charon and deacon, which run twice per sample), so give it on the command line (or in `-params-file`), not in a `-c` config, which is read too late to change them. Memory still decides which tasks start |
| `--blast_threads` | `16` | threads for each local BLAST task; at most `--max_cpus`, so raise both on a large machine |
| `--min_eval_qual`, `--min_eval_length` | `7`, `140` | the evaluation filter: the reads passing these are BLAST searched, and the summary also gives leak rates on them, the same reads for every method (see [docs/details.md](docs/details.md)) |
| `--blast_filtered_per_stratum` | `100` | filtered reads BLAST searched per stratum (quality band x length band), sample and method, a seeded random sample: at most 800 per sample and method (0: none) |
| `--blast_uncalled_per_stratum` | `100` | Charon's uncalled reads BLAST searched per stratum (confidence band x uncalled reason), sample and method, a seeded random sample: at most 800 per sample and method (0: none) |
| `--uncalled_confidence_edges` | `2,4,7` | Charon confidence band edges (`confidence_band`, the uncalled strata) |
| `--charon_guard_compression`, `--charon_guard_unique_prop` | from `--charon_args`, else Charon's | Charon's low-complexity guard thresholds, for `uncalled_reason` |
| `--annotation` | `false` | annotation class of each read's human alignment (`annot_class`), from the two files below |
| `--annotation_repeatmasker`, `--annotation_censat` | the T2T-CHM13 v2.0 RepeatMasker `.out` and Cen/Sat v2.1 BED URLs | each downloaded once into `<store_dir>/t2t_annotation/`; a local path is used instead (and turns `--annotation` on) |
| `--hprc_donors` | `false` | HPRC donor analysis (`workflows/hprc_donors.nf`; only for samples from HPRC donors): donor-distinguishing sites (T2T coordinates); each sample's two HPRC release 2 assemblies downloaded once (md5-checked) into `<store_dir>/hprc_assemblies/<sample>/` and listed in `<outdir>/donor_assemblies.csv` |
| `--donor_assembly_index` | `resources/hprc_release2_assemblies.csv` | where the assemblies come from: CSV `sample_id,haplotype,assembly,assembly_md5` (the 30 donors of `manifests/human_nanopore.csv`; HPRC's own release 2 index has the same columns) |
| `--donor_assemblies` | unset | your own CSV `sample_id,hap1,hap2` instead of the download (implies `--hprc_donors`) |
| `--hprc_vcf` | the HPRC release 2 MC v2.1 CHM13 wave VCF (URL) | with `--hprc_donors`: each donor's SNVs into `<store_dir>/donor_variants/`; the URL is downloaded once (2.5 GB, with `.tbi`) into `<store_dir>/hprc_vcf/`; a local copy (with `.tbi`) instead, or `''` for none |
| `--af_source`, `--af_vcfs`, `--af_tag` | `1000g`, unset, `AF` | allele frequencies of the donors' SNVs: `1000g` (1000 Genomes on CHM13v2.0, 24 VCFs downloaded once, ~10 GB), `gnomad` (gnomAD v3.1.2 on CHM13, 43 GB, md5-checked) or `none`; `--af_vcfs` a glob of local VCFs instead. Written with the SNVs to `<outdir>/donor_variants/<sample>.tsv.gz` |
| `--af_min_span` | `0.9` | donor_af fails if a frequency VCF's region query comes back short (a `bcftools` read can die partway through a file and still exit 0): the smallest share of a contig's requested positions that must lie at or before the last position returned for it. `0` turns the check off |
| `--max_downloads` | `4` | input downloads at once |
| `--max_cpus`, `--max_memory` | `16`, `128.GB` | caps for any one task; `-profile local` suits a laptop |

`nextflow run main.nf --help` lists every parameter (from `nextflow_schema.json`). Parameters are checked against it
before anything starts, so a wrong value or type stops the run with a message. Where each process publishes its outputs
is set in `conf/modules.config`.

## Testing

Every process has a stub, so a stub run checks the whole workflow (channels, joins, outputs) in a minute without
containers, tools or data. Give it a scratch `--store_dir`, as stub runs write placeholder indexes there:

```bash
nextflow run main.nf -stub -profile local --input samples.csv --charon true --charon_host_only true --deacon true \
  --deacon_sensitive true --nohuman true --evaluate_host true --evaluate_microbial true --blast_unmapped true \
  --refs <any small FASTA> --store_dir /tmp/stub_store --outdir /tmp/stub_out
```

The Python in `bin/` and `analysis/` has unit and end-to-end tests: `python -m unittest discover -s tests`.

## Outputs

Per sample, in `<outdir>/<sample>/`:

- `<sample>_<tool>_summary.csv`: counts and rates for each tool: host, microbial and unclassified calls, host reads that
  map elsewhere, and leaks by tier;
- `<sample>_<tool>_leaks.csv.gz`: every read called microbial, with its features, mapping, BLAST hits and leak tier
  (1 called microbial, 2 maps to human, 3 BLAST human hit, 4 human-specific BLAST hit). The best human and the best
  non-human BLAST hit each have their score, subject accession and coordinates on the subject and on the read
  (`human_acc`, `human_qstart`, `human_qend`, `nonhuman_hit`, `nonhuman_qstart`, `nonhuman_qend`; see
  [docs/details.md](docs/details.md));
- `<sample>_<tool>_calls.csv.gz`: every read and its call, with `read_length`, `read_mean_q` and, for the reads kept,
  `read_compression` and `read_gc` (GC fraction) (both are `.parquet` instead when `pyarrow` is installed);
- `<sample>_<tool>_strata.csv`: the BLAST scope's strata sizes (see [docs/details.md](docs/details.md));
- `<sample>_<charon method>_scores.parquet`: Charon's scores for every read, with `uncalled_reason` and `confidence_band`;
  `<sample>_<charon method>_uncalled.parquet` and `_uncalled_strata.csv`: the uncalled reads, mapped, with their BLAST
  sample (with `--evaluate_microbial`);
- `<sample>.read_quals.tsv.gz`: every input read's length and mean quality, the same for every tool;
- `annotation/annotation_background.tsv`: bases per annotation class of T2T (with the annotation options);
- `<sample>_donor_sites.parquet`: donor-distinguishing sites of the reads kept (with `--hprc_donors` or
  `--donor_assemblies`); `donor_assemblies.csv` and `donor_variants/<sample>.tsv.gz` (each donor's SNVs and allele
  frequencies, for `analysis/identifying_content.py --donor_variants_dir`);
- `<sample>_truth_check.csv.gz` and `<sample>_truth_check_strata.csv`: for a sample with a `truth` table, the reads
  with non-human truth that a method did not keep, mapped and BLASTed;
- `blast/`, `mapped/`, `reads/`: BLAST results, alignments and the reads each tool kept.

`<outdir>/pipeline_info/` has the run report and the time and memory of every task. See [docs/details.md](docs/details.md)
for the leak tiers, BLAST, paired reads and other details.

## Replicating our analyses

**Hall et al. metagenomes.** The artificial and simulated metagenomes from Hall et al., nanopore and Illumina, are in
`manifests/hall_ont.csv` and `manifests/hall_illumina.csv` (artificial and simulated in each), which point at the original reads on Zenodo. The originals are grouped by source genome and
Charon fits its model on the first reads, so these manifests set `shuffle=true`: the pipeline shuffles each file
(`seqkit shuffle`, seqkit 2.14.0, seed `--shuffle_seed`, default 11; the same seed for both files of a pair keeps the
mates in step) before running the classifiers. Shuffling holds the file in memory, up to a few times its gzipped size.
With `--keep_downloads true`, as `run_hall.sh` sets, the reads are downloaded once into `<store_dir>/downloads` and kept
for later runs; otherwise reads given as URLs are staged in the work directory and removed by eager cleanup.
`analysis/run_hall.sh` runs both:

```bash
BLAST_DB=/db/blast/core_nt analysis/run_hall.sh results/hall
```

By default it fetches the `charon_big` and `charon_big_host_only` indexes, pinned to the Zenodo records above
(`ONT_RECORD`, `ILLUMINA_RECORD`); set `CHARON_DB_ONT`, `CHARON_DB_ILLUMINA`, `CHARON_DB_HOST_ONLY_ONT` and
`CHARON_DB_HOST_ONLY_ILLUMINA` to use other indexes (uncompressed local paths), and `REFS` to use a local copy of the
reference instead of downloading it. The human BLAST database is NCBI's `human_genome` beside `BLAST_DB` unless
`BLAST_HUMAN_DB` gives another (`--blast_human_db`), since `core_nt` has no human chromosomes. Read complexity is not
computed for these runs (`--kept_complexity false`). The script keeps the work directory (`--eager_cleanup false`) and
runs with `-resume`, so running it again reuses every task whose inputs have not changed. `READ_TYPES=ont` (or `illumina`) runs only one of
the two.

The manifests' `truth` column gives the artificial samples Hall's `read2truth` tables from Zenodo, so the truth check
runs for them (the reads with non-human truth that a method did not keep are mapped and BLASTed). The simulated
samples have no truth table on Zenodo (their truth is in the read names): give one as `TRUTH_SIMULATED_ONT` /
`TRUTH_SIMULATED_ILLUMINA` (`read_id<TAB>label`, a path or URL), and a curated table for an artificial sample as
`TRUTH_ARTIFICIAL_ONT` / `TRUTH_ARTIFICIAL_ILLUMINA`. The samplesheet each run used, with these filled in, is written
to `<outdir>/<ont|illumina>/samplesheet.csv`; a sample left without a table is named on the terminal.

The reads come from these Zenodo records:

| Dataset | Zenodo record | Files |
|---|---|---|
| Simulated, Illumina | [8339791](https://zenodo.org/records/8339791) | `metagenome_R1.illumina.fq.gz`, `metagenome_R2.illumina.fq.gz` |
| Simulated, nanopore | [8339789](https://zenodo.org/records/8339789) | `metagenome.ont.fq.gz` |
| Artificial, both | [10472796](https://zenodo.org/records/10472796) | `all_1.illumina.fq.gz`, `all_2.illumina.fq.gz`, `all.ont.fq.gz`, `read2truth.{illumina,ont}.tsv` |

Set `shuffle` to `true` in your own samplesheet rows to shuffle other read files the same way.

**Human samples (HPRC).** `manifests/human_nanopore.csv` (and a 10-sample `human_nanopore_mini.csv`) and
`manifests/human_illumina_paired.csv` list public HPRC reads on S3 (the `bam` column; the Illumina CRAMs have
`paired` set to `true`). They are HPRC release 2 samples chosen so that none of
their assemblies is in the Charon index: the indexes are built from the
[charon-index-build](https://github.com/rmcolq/charon-index-build) manifests (`manifests/<profile>/human_assemblies.tsv`),
which leave these samples out. Reads from a sample whose assembly is in the index would test recall of sequence the
index already holds, not of unseen human genomes.

`analysis/run_hprc.sh` runs both, with every method (nohuman with HPRC release 2 too, as `nohuman_r2`), host and
microbial evaluation, BLAST against `core_nt` and NCBI's `human_genome` beside it (or `BLAST_HUMAN_DB`), the T2T
annotation class (`--annotation`) and the HPRC donor analysis (`--hprc_donors`, about 64 GB downloaded once into the
store directory); add e.g. `--hprc_donors false` after the output directory to turn one off:

```bash
BLAST_DB=/db/blast/core_nt CRAM_REF=/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa analysis/run_hprc.sh results/hprc
```

`ONT_MANIFEST=human_nanopore_mini.csv` runs the 10-sample set, `READ_TYPES=ont` (or `illumina`) only one of the two, and
the kept reads which map nowhere are BLASTed too (leak tier 1a; `BLAST_UNMAPPED=false` turns it off). `run_hall.sh`
leaves it off, as most kept reads in the Hall mixtures are truly microbial. The inputs are large, so eager cleanup
stays on and `MAX_SAMPLES` (default 1) samples are in flight at once. The other variables are as for `run_hall.sh`.

The Illumina CRAMs are CRAM 3.0 without an embedded reference, so they need the 1000 Genomes GRCh38 reference they
were aligned to (`GRCh38_full_analysis_set_plus_decoy_hla.fa`, named in their `@SQ UR` tags).

**Figures and tables.** The analysis scripts in `analysis/` run on the pipeline's output, including
`variant_sites.py` (the known variant positions the reads a method kept span, with population allele frequencies,
from the frequency VCFs `--hprc_donors` downloads and no donor genotypes); see
[analysis/README.md](analysis/README.md).
