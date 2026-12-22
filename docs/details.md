# How the pipeline works

Details behind the options and outputs in the [README](../README.md).

## Paired reads (Illumina)

Give paired input in the `--input` samplesheet, one of:

| Input | Samplesheet columns |
| --- | --- |
| BAM/CRAM of read pairs (e.g. 1000 Genomes high-coverage CRAM) | `bam`, with `paired` set to `true`, plus `--cram_ref <reference.fa>` for a CRAM |
| FASTQ pairs | `fastq_1` and `fastq_2` |

FASTQ pairs are recognised as pairs by their second file; a BAM/CRAM needs `paired`, because the file does not say whether
it holds pairs.

A BAM/CRAM is converted to R1/R2 FASTQ (primary alignments, reads without a mate dropped). Paths can be local or
`s3://`. Each pair travels through the pipeline as one item: charon, deacon and nohuman take both files and call
the pair together, and minimap2 maps pairs with the short-read `sr` preset (the stored minimap2 index is named by
preset, so paired and `--read_type illumina` runs build and keep their own). `--host_eval_reads` counts pairs: that many of
the reads each method calls host are sampled at random (seed `--shuffle_seed`, the same pairs from both files) and
mapped. In
the evaluation a pair is described by its longer alignment, and `mates_mapped` records how many mates mapped.
Mixed paired and single-end input in one run is not supported. For BLAST, both mates of a pair with an alignment in the
human regions are searched (taken from the reads the method kept), whether or not the other mate mapped.

The versions of the tools that ran are written to `<outdir>/pipeline_info/<date>/software_versions.yml`.

## Build and store minimap2 index of the reference

Mapping to `--refs` uses a minimap2 index which is built once and kept in `<store_dir>/minimap2/`, so that mapping tasks
load it instead of rebuilding it from the FASTA. The first run which maps (`--evaluate_host` or `--evaluate_microbial`)
builds it, later runs and all methods reuse it, and the path is printed at the start of the run. The size of the
reference is part of the name, so a changed reference is indexed again. `--store_dir` should be an absolute path.

Building a human-sized index natively takes about 2 minutes and 3.5 GB of memory (minimap2 2.26, 8 threads). The index step
runs in a container like the other steps, and under emulation or a small memory limit, such as an amd64 container on Apple
Silicon, it can be very slow or be killed. In that case build the index natively and copy it to the logged path:

```
minimap2 -x map-ont -t 8 -d <store_dir>/minimap2/<name from the log> <reference.fa.gz>
```

The preset has to match the one the pipeline maps with, `map-ont` or `sr` with `--read_type illumina`.

## Leak tiers

Reads called microbial are assigned a `leak_tier` in the per-sample outputs (`*_leaks.parquet`, `*_full.csv`).
Each tier is a subset of the one above:

| Tier | Meaning |
| --- | --- |
| 1 | Called microbial |
| 2 | Tier 1 and maps to a human contig of the reference (`--ref_bed`), i.e. not unmapped, EBV, fungi or another contaminant, with the alignment covering at least `--leak_min_aligned_prop` of the read (default 0.5) at MAPQ `--leak_min_mapq` or more (default 10) |
| 3 | Tier 2 and a BLAST human hit with `--blast_min_cov` query coverage and `--blast_min_pident` identity (defaults 80% and 90% for Illumina, 50% and 70% for nanopore) |
| 4 | Tier 3 and the best human bitscore is at least `--blast_bitscore_ratio` times the best non-human bitscore (human-specific, not a shared region) |

The tiers are nested by construction: tier 3 counts only tier 2 reads, so it can never exceed tier 2. BLAST is asked about
more reads than tier 2 holds: every kept read with an alignment touching a human contig, at any MAPQ and including
supplementary and secondary alignments, with both mates of a pair (within the BLAST scope: see "BLAST scope" below).
The extra reads (`map_state` `human_weak` or `both`) keep their BLAST results in the per-read tables but do not count in
tiers 3 and 4.

**Tier 1a** (`--blast_unmapped`, off by default) sits beside the chain. The reads a method kept which map nowhere in the
reference (neither to a human contig nor to EBV, fungi or Mycoplasma) are added to the same pooled, cached BLAST search.
A read is tier 1a if it then has a human hit passing the tier 3 thresholds, and `leak_tier1a` is 2 if it also passes the
tier 4 test. The summary gives `num_kept_unmapped`, `num_kept_unmapped_blast_searched`, `blast_unmapped_complete`,
`num_leak_tier1a[_specific]`, `leaks_per_million_tier1a[_specific]` and `prop_searched_leak_tier1a[_specific]`, in both
views. They are empty without `--blast_unmapped`. On low-quality samples the unmapped reads can be many, so it adds BLAST
time. Reads mapped only to a confounder (`map_state` `non_human`) are in neither the tier 2 search nor the tier 1a one:
their mapping result stands and they are never BLASTed.

**Complexity.** With `--kept_complexity` (the default; `analysis/run_hall.sh` turns it off), every read a method kept gets
`read_compression`: the gzip-compressed size of its sequence over its length, Charon's own measure, so the methods can be
compared on it. For a pair it is over both mates. Low values are low-complexity sequence. The summary gives the median for
the kept reads and for tiers 2, 4 and 1a (`median_compression_kept/tier2/tier4/tier1a`). The same step gives each kept
read `read_gc`, its GC fraction: (G+C)/(A+C+G+T), case-insensitive, ignoring N and other symbols, over both mates for a
pair, and empty for a read with no A, C, G or T. Both columns are in `*_calls` and `*_leaks`, and empty for the reads a
method did not keep. A complexity file from before `read_gc` (no `gc` column) still merges, with `read_gc` empty.

The tier 2 alignment filter matters because the reference holds no bacteria: on the Hall et al. artificial nanopore
reads, microbial reads called microbial often had a short, low-MAPQ hit to T2T (median 6% of the read aligned, MAPQ 1),
while human reads left in the microbial output aligned along most of their length (median 95%, MAPQ 60). Identity
does not separate them, as nanopore reads that leak are often of low quality (~75% identity).

`core_nt` leaves out eukaryotic chromosomes, so its human hits are only clones and short records, and a long human
read rarely gets a hit covering most of it. So each read is also searched against a human genome database, by default NCBI's
`human_genome` beside `--blast_db` (fetched there with `update_blastdb.pl --decompress human_genome`), or the one
`--blast_human_db` gives (a path as for `--blast_db`). Its best hit there is the read's human hit for tiers 3 and 4. A
local run with no `human_genome` beside `--blast_db` and no `--blast_human_db` stops at the start; `--blast_human_db none`
runs without one. A remote search has none. `--blast_db` is then searched only with
human excluded, for the best non-human hit: the unfiltered `--blast_db` search, which without a human database gives the
human hits, would add a third slow pass over `core_nt` for nothing the other two lack. The taxa columns (`taxids`,
`names`, `top_hit`) then come from the non-human hits plus human, and the top hit is whichever of the best human and
non-human hits scored higher.

The `--blast_db` searches use `-task megablast`. The `--blast_human_db` search uses `dc-megablast` for nanopore reads,
which finds hits in error-rich reads that megablast misses, and megablast for Illumina. `dc-megablast` is not used against
`core_nt`, where it is far too slow (one chunk of ~5,000 nanopore reads did not finish in 20 hours), so for nanopore reads
`--blast_human_db` is the sensitive human search. For nanopore reads the best human bitscore (dc-megablast against
human_genome) is therefore compared with a best non-human bitscore from megablast against core_nt, in the tier 4 /
strong-human ratio test and when the higher bitscore decides between weak human and weak non-human. The two tasks score
differently (dc-megablast extends further through sequencing errors), which can favour the human side; this is a
deliberate trade for sensitivity and should be stated in the Methods. Illumina reads use megablast for both.
`--blast_task` sets the task for all searches. Every search keeps hits down to the tier 3 identity (at most 85%). Cached BLAST results are kept per database
and its release date, task, identity, `--blast_max_targets` and human database (with its release date and task):
`<store_dir>/blast_cache/<db>-<date>_<task>_pid<identity>_max<n>[_human-<db>-<date>-<task>]/`, so changing any of them,
or updating a database, searches again. The release date is `last-updated` in the database's
`<db>-nucl-metadata.json` (written by `update_blastdb.pl`), else the date of its `.nal` or `.nsq` file. A failed or
timed-out search is not retried under `-resume` (it would most likely fail again); rerun without `-resume` to retry it.

Tiers 2-4 need the microbial reads mapped, which `--evaluate_microbial` switches on. Without it only tier 1 is
measured: the summary leaves the `*_microbial_unmapped/map_ebv/map_host` and tier 2-4 columns empty
(they are not zero), and `microbial_mapped` is `False` in the per-read tables. Likewise, without `--evaluate_host` the
`*_host_sampled/unmapped/map_ebv/map_host` columns are empty.

Tier 4 needs `--evaluate_microbial` with `--blast_nonhuman` (the default), which adds a BLAST search with human (taxid 9606)
excluded. A read searched that way with no non-human hit is human-specific. With `--blast_nonhuman false` the tier 4 columns
of the summary are empty (not assessed), and the BLAST results are cached apart from those of runs with the non-human search
(`<cache>_no-nonhuman/`), so neither is mistaken for the other.

### Leaks among reads that pass a quality filter

The leak rates on all reads (`num_leak_tier<N>_<method>`, `leaks_per_million_tier<N>_<method>`) are not like for like
between methods. Charon drops reads below its own length and quality limits before classifying (status `F`): they count
in its denominator but can never leak. The other tools classify every read, and the reads they leak are mostly of
very low quality (on the Hall et al. artificial nanopore reads, most human leaks had a mean quality of Q4-7, against
Q15.7 for the microbial reads kept). A low-quality sample therefore makes the other tools look much worse than Charon,
whether or not Charon classifies the reads it keeps any better.

So the summary gives every count twice, in two views with the same columns: on all reads, and on the reads with a mean
quality of at least `--min_eval_qual` (default 7) and a length of at least `--min_eval_length` (default 140), the same
reads for every method (the thresholds are in `eval_min_qual` and `eval_min_length`). Columns of the second view have
`_pass` before the method name. In each view every proportion and rate has one denominator, `num_reads[_pass]_<method>`:
every input read in the view (counted from the input by `read_qualities`, the same for every method), whatever the
method did with it, including the reads Charon filtered out and any missing from a method's output (which count as not
leaked; their cost on the microbial side shows in the other columns). Without read qualities, the reads in the method's
output are the denominator and the `_pass` columns are empty.

| Column | Meaning |
| --- | --- |
| `num_reads[_pass]_<method>` | the denominator: input reads in the view |
| `num_host`, `num_microbial`, `num_unclassified`, `num_filtered`, `num_missing` | reads called host, called microbial (the reads the method keeps), left unclassified, filtered before classification (Charon's `F`), and input reads absent from the method's output; together they make `num_reads` |
| `num_not_filtered` | `num_host` + `num_microbial` + `num_unclassified` |
| `prop_host`, `prop_microbial`, `prop_unclassified`, `prop_filtered`, `prop_missing` | the counts over `num_reads` |
| `num_leak_tier<N>`, `leaks_per_million_tier<N>` | reads at leak tier N or above, and per million reads of the view |
| `leaks_per_kept_tier<N>` | reads at leak tier N or above over `num_microbial`, the share of what the method keeps that leaks |
| `num_tier2_blast_searched`, `blast_complete` | tier 2 reads which were BLAST searched, and whether that is all of them |
| `prop_searched_leak_tier3`, `prop_searched_leak_tier4` | tier 3 and 4 reads among the tier 2 reads which were searched |

A tier 2 read which was never BLAST searched (left out by `--blast_max_reads`, or a `--blast_skip_methods` method with no
cached result) cannot reach tiers 3 and 4. When `blast_complete` is `False`, the tier 3 and 4 counts are a lower bound,
the run log warns, and `prop_searched_leak_tier3/4` are the rates to use. Each read's `blast_searched` is in the per-read
tables. The qualities come from the input reads (`read_qualities` in
`modules/utils.nf`, once per sample): mean quality is the Phred score of the mean error probability, and a pair is one
read with both mates' bases. Every read's `read_length` and `read_mean_q` are also in the per-read tables (`*_calls`,
`*_leaks`), including reads which do not map.

BLAST searches the reads which were called microbial and have an alignment to the human reference, and with
`--blast_unmapped` those which map nowhere, within the BLAST scope below (`modules/blast.nf`, which takes any number of
FASTA files). With `--fasta_csv sample,label,fasta`, `main.nf` runs only the same BLAST step, on FASTA
files you choose (`workflows/blast_fasta.nf`), and `analysis/unmapped_human_reads.py` uses it to check those reads where there is a truth table. With `--blast_db` the search is local: give the database path without extensions, e.g.
`--blast_db /db/blast/core_nt`, or a directory holding a database named after it (`/db/blast/core_nt/core_nt.*`), `core_nt` or `nt`. The taxonomy files (`taxdb.btd`, `taxdb.bti`,
`taxonomy4blast.sqlite3`) must be in the same directory: the run stops at the start if `taxonomy4blast.sqlite3`, which the
non-human search needs, is missing, and warns if `taxdb` (organism names) is. `core_nt` is NCBI's default for web BLAST and much smaller than `nt`.
Without `--blast_db` the search is remote, against NCBI's `nt`, which is slow and rate limited.

Each search reads the whole database, so the time is set by the number of searches rather than the number of reads. The
reads of all samples and methods are therefore searched together, once every sample has been classified and mapped:

- a read is searched once per sample, however many methods let it through, and not at all if its result is already in the
  cache. Results are kept per read, both databases' hits together, in `<cache>/<sample>/<read>.txt` with a `.done`
  marker, where `<cache>` is the folder named by the databases, their releases and the search settings (above, and
  printed at the start of a run as `BLAST cache: …`); `--blast_cache false` keeps them in the task instead. `--store_dir` should be an absolute path.
  The cache folder does not depend on the BLAST output columns: results cached before `qstart` and `qend` were added
  are still used, and their reads have empty `*_qstart` / `*_qend`. To get them for such reads, search them again
  (remove their `.done` and `.txt` files, or use another `--store_dir`);
- the reads are searched in chunks of `--blast_chunk_reads`: by default 5000 for a local search (up to four chunks at once,
  memory allowing: each asks for 64 GB), and 20 for a remote one, sent one chunk at a time. A local search uses
  `--blast_threads` threads (default 16). Against `core_nt` BLAST splits the database between them, which keeps few
  of them busy (~1.6 of 16); splitting the reads instead (`-mt_mode 1`) is only worthwhile for a database much smaller
  than `core_nt`, so it is used for the `--blast_human_db` search only;
- a local search has one attempt of up to 9 hours, so a chunk's two searches end within its 30-hour limit. A
  remote search is tried up to five times with a growing wait, and abandoned after `--blast_remote_timeout` (default `20m`)
  times the attempt number (20m, 40m, 60m, 80m, 100m). A search which finished is not repeated;
- which reads are searched is set by the BLAST scope (below): every read passing the evaluation filter, plus a stratified
  sample of the filtered reads. `--blast_max_reads` (default: all) caps the passing reads at a fixed random sample of that
  many per sample and method, for test runs. `--blast_skip_methods charon_host_only` (comma-separated)
  searches nothing new for those methods: only reads already in the BLAST cache count for their tiers 3 and 4;
- a read whose search still fails, or whose chunk task fails (killed, out of memory, out of time), is written as `failed` and gets
  `blast_failed = true` in the leak tables. It is counted in `num_microbial_map_host_blast_failed_<classifier>` and is neither
  shown to be human nor shown to be non-human. The run does not stop and the summaries are still written;
- the summaries are written once the search is done, so with several samples they all come near the end of the run. A sample's
  slot (`--max_concurrent_samples`) is freed once every method has classified and mapped it, not when its summary is written;
- the reads that BLAST is asked about (unique, before the scope's selection) are published as
  `<outdir>/<sample>/<sample>_<method>_blast_queries.fasta.gz`, so the BLAST step can be run again later, for example against a
  local database or after remote searches failed. Read ids match the classifier's, so the hits can be joined back to the leak tables.

### BLAST scope

The reads BLAST searches are chosen the same way for every method, from each read's own length and mean quality
(`read_qualities`: the Phred score of the mean error probability, as Charon's since v1.1.9), never from a method's calls
or Charon's `F` status (`bin/blast_scope.py`, used by `pool_blast_queries.py` and `evaluate.py` alike):

- **Candidates.** A kept read is a candidate if it has any alignment (primary, supplementary or secondary) to a human
  contig, whatever its MAPQ or length, or (with `--blast_unmapped`) no alignment at all. A read whose alignments are all
  to non-human contigs (EBV, fungi, Mycoplasma) is not searched: its mapping result stands. A read with both human and
  non-human alignments (`map_state` `both`) is searched.
- **Passing reads** (`passes_filter`: mean quality at least `--min_eval_qual`, default 7, and length at least
  `--min_eval_length`, default 140) are all searched.
- **Filtered reads** are searched only as a stratified random sample: `--blast_filtered_per_stratum` reads (default
  100; 0 for none) per sample, method and stratum, so at most 800 per sample and method. The strata are a cross of quality bands (`q0-4`, `q4-7`, `q7+`) and length bands
  (`len0-70`, `len70-140`, `len140+`), less the passing cell (`q7+_len140+`): 8 strata. The band edges follow the
  cutoffs (with `--min_eval_qual 10` the quality bands are `q0-4`, `q4-10`, `q10+`). A stratum's sample is the reads
  with the lowest SHA-1 of `<--shuffle_seed><TAB><sample><TAB><read id>`: a uniform random sample, the same every run,
  and a read sampled for one method is sampled for every method whose stratum holds it, so the cache serves them all.
  The default, 100, is the paper runs' number.

The stratum sizes, for extrapolating from the sample to every filtered read, are in `<sample>_<method>_strata.csv`
(`stratum`, `n_reads` the candidates in it, `n_sampled`, `n_searched`, `n_failed`; the stratum `pass` is the passing
candidates) and, as the BLAST step saw them, in `<outdir>/blast_strata.tsv`.

### Per-read columns for the five categories

The per-read tables (`*_leaks`, and the truth check's table) carry, besides the tier columns:

| Column | Meaning |
| --- | --- |
| `map_state` | `unmapped` (no alignment), `human_good` (only human alignments, the best passing tier 2's aligned proportion and MAPQ tests), `human_weak` (only human alignments, the best failing them), `non_human` (only alignments to other contigs), `both` (human and non-human alignments); empty for a read that was not mapped (a host read outside the mapped sample). Also in `*_calls` |
| `human_aln_good` | the best human alignment passes tier 2's tests (empty without one); says whether a `both` read is binned as a good or a weak human alignment |
| `human_aln_*`, `nonhuman_aln_*` | the best human and the best non-human alignment: `ref`, `ref_name`, `pos` (1-based), `mapq`, `length` (read bases aligned), `prop` (of the read; for a primary, with its mate's supplementary pieces, as `total_aligned_prop`), `identity` (1 - NM / alignment columns), `type` (`primary`, `supplementary` or `secondary`). The best is the primary if it is on that side, else the highest alignment score. A secondary has MAPQ 0, so a human secondary never passes tier 2's tests |
| `passes_filter` | the read passes `--min_eval_qual` and `--min_eval_length` (True for every read when there is no read quality table). Also in `*_calls` |
| `filter_stratum` | the stratum of a read failing the filter, else empty |
| `blast_searched`, `blast_failed` | the search of the read finished; it failed |
| `blast_sampled`, `blast_stratum` | the read was searched as part of the stratified sample of filtered reads, and its stratum |
| `blast_any_hit` | the read was searched and has a hit, human or not |
| `human_bitscore`, `human_qcov`, `human_pident`, `human_hit` | the best human hit (by bitscore): bitscore, query coverage (%), identity (%), and where (`accession:start-end`) |
| `human_acc`, `human_qstart`, `human_qend` | the same hit's subject accession, and where it lies on the read (1-based, inclusive). For a pair, the mate whose BLAST result was kept |
| `nonhuman_bitscore`, `nonhuman_qcov`, `nonhuman_pident`, `nonhuman_acc`, `nonhuman_taxid`, `nonhuman_name` | the best non-human hit: bitscore, coverage, identity, subject accession, taxid and organism name (needs `taxdb` beside `--blast_db`) |
| `nonhuman_hit`, `nonhuman_qstart`, `nonhuman_qend` | the same hit's place on the subject (`accession:sstart-send`, e.g. to find which mitochondrial gene was hit) and on the read |

Every column of a best hit comes from the same BLAST line. `*_qstart` and `*_qend` are empty for reads whose result
came from a cache written before they were added (below).
| `blast_human_pass` | a human hit passing `--blast_min_cov` and `--blast_min_pident` (tier 3's BLAST test, whatever the mapping) |
| `blast_human_specific` | that, and the human bitscore at least `--blast_bitscore_ratio` times the best non-human one (tier 4's test) |
| `human_aligned_bases` | read bases covered by the read's primary and supplementary alignments to human contigs (`--ref_bed`), each base counted once where pieces overlap; secondary alignments and pieces on other contigs (EBV, fungi, ...) do not count. For a pair, the mate with more such bases. 0 for a mapped read with no human piece; empty for a read that was not mapped. Also in `*_full.csv` |
| `human_aligned_frac` | `human_aligned_bases` / the read length (from the SAM record), so at most 1 |
| `blast_human_aligned_bases` | only for a read with no human alignment (`human_aligned_bases` 0 or empty) and `blast_human_pass`: the best human hit's query coverage × the read length (`read_length`, else the SAM's, else the classifier's). Empty otherwise. From BLAST, not minimap2, so kept apart from `human_aligned_bases` |
| `guard_escape` | Charon methods, released (kept) reads only: `compression` below the guard's compression threshold but `microbial_unique_prop` at least the guard's unique-share threshold (default 0.25 and 0.3; see "Charon's scores and uncalled reads"). The guard holds a read back only when both are below, so these low-complexity reads pass it. False for the other kept reads; empty for the reads not kept, for other methods and for a host-only index. Report only: the guard is not changed. The summary counts them as `num_guard_escape_<method>` |

How much of a read is human: `mapped_prop` covers the primary alignment only; `total_aligned_prop` (tier 2's test) adds
the supplementary pieces on any contig, overlaps counted twice, so it can exceed 1 (a 12,286 bp read with a 443 bp
primary on chr17 and 29 supplementary pieces of 12,822 bp in all has 1.08); `human_aligned_frac` counts each read base
once, on human contigs only. The human bases a method releases are therefore given two ways in
`analysis/five_categories.py`: `bases_per_gb`, the whole lengths of the reads in a category per Gb of input, and
`human_aligned_bases_per_gb`, their human aligned bases per Gb of input, the paper's headline figure. Tables written
before these columns existed need `evaluate_summary` run again (`-resume` reruns only that step).

The kept reads are mapped with minimap2 `--secondary=yes -N 5`, so a non-human alignment beside a human primary (and the
other way round) is seen. The primary alignment, its MAPQ, and every count from the mapping (tiers 1, 2 and 1a, the
mapping columns, `unmapped`) are as before: they read only primary and supplementary records. Secondary records carry
no sequence (`*`), so the SAM grows by a few hundred bytes to a few KB (long CIGAR) per secondary, only for reads that
have them.

### Truth check

For a sample with a truth table (samplesheet column `truth`: `read_id<TAB>label`, no header, e.g. `read2truth.ont.tsv`
or its curated version; a label in `--truth_human_labels`, default `human`, is human), the reads with non-human truth
that any method did not keep (removed as human, left unclassified, or filtered out by Charon) are investigated as the
kept reads are: all of them mapped (`<sample>/mapped/<sample>.truth_check.microbial.sam`), and BLASTed under the same
scope, as the label `truth_check`. The result is `<sample>/<sample>_truth_check.parquet` (or `.csv.gz`), one row per
read: `truth`, `not_kept_by` (the methods that did not keep it, comma-separated) and the per-read columns above, with
`<sample>_truth_check_strata.csv`. Without a `truth` column nothing changes. With the kept reads' `*_leaks` tables this
covers every read whose call disagrees with the truth, for the disagreement table.

### Charon's scores and uncalled reads

For each Charon method (`charon`, `charon_host_only`), `<sample>_<method>_scores.parquet` (or `.csv.gz`) has one row per
read of Charon's report, every read (C, U and F), not only the leaks, so it can be joined on `read_id` to any method's
tables (`bin/read_scores.py`):

| Column | Meaning |
| --- | --- |
| `read_id`, `sample_id`, `classifier`, `status` | as in `*_calls`; `status` is C (called), U (uncalled) or F (filtered) |
| `call` | `human`, `microbial` (host-only: `non_host` reads count as `microbial`, as in `*_calls`), `unclassified` or `filtered` |
| `length`, `mean_quality`, `num_hashes`, `confidence`, `compression` | Charon's own columns |
| `p_<cat>`, `<cat>_num_hits`, `<cat>_prop`, `<cat>_unique_prop` | per index category (full index: `human`, `microbial`): probability, k-mer hits, share of hits, share of hits unique to the category |
| `uncalled_reason` | for U reads: `guard` if the read meets Charon's low-complexity guard (v1.2.0: `compression` below `--low_complexity_compression` and `microbial_unique_prop` below `--low_complexity_unique_prop`; such a read would otherwise have been called microbial), else `low_confidence`. Recomputed from the report: Charon does not record it. A U read meeting the guard condition is `guard` even if it might also have failed the confidence test. Host-only index: always `low_confidence` (no microbial category, no guard) |
| `confidence_band` | `conf0-2`, `conf2-4`, `conf4-7`, `conf7+` (edges `--uncalled_confidence_edges`, each band `[lo, hi)`) |
| `read_length`, `read_mean_q`, `passes_filter`, `filter_stratum` | the read's own length and quality, and the evaluation filter, as in the other tables |

Scores are stored as 32-bit floats. Size: about 1 M reads per HPRC sample; a worst case with random floats was 97 MB for
1.26 M reads, and real scores (many 0s and 1s) compress better. The guard thresholds come from
`--charon_guard_compression` / `--charon_guard_unique_prop`, else from `--charon_args`, else Charon's defaults (0.25 and
0.3; pairs 0.3 and 0.3); the summary records them (`charon_guard_compression`, `charon_guard_unique_prop`,
`uncalled_confidence_edges`) with `num_uncalled_guard_<method>` and `num_uncalled_low_confidence_<method>`. For a
Charon release before v1.2.0 (no guard) give `--charon_guard_compression 0`.

**Uncalled reads** are held back, not released and not discarded, so with `--evaluate_microbial` they are investigated
like the kept reads: all of them mapped with the kept reads' settings (`<sample>/mapped/<sample>.<method>_uncalled.microbial.sam`),
and a seeded stratified sample of them BLASTed through the same pooled, cached search, as the label `<method>_uncalled`.
The strata are `uncalled_stratum` = `<confidence_band>_<uncalled_reason>` (8 with the defaults), among the U reads
passing the evaluation filter that are BLAST candidates (a human or `both` alignment, or none with `--blast_unmapped`;
non-human-only reads are not searched). `--blast_uncalled_per_stratum` reads (default 100, so at most 800 per sample
and Charon method; 0 for none) are sampled per sample, method and stratum, by the same seeded hash as the filtered reads' sample. The result is
`<sample>_<method>_uncalled.parquet`: one row per U read, with the scores table's columns, `uncalled_stratum` and the
per-read mapping and BLAST columns of the leak tables (`blast_sampled` and `blast_stratum` mark the sample), and
`<sample>_<method>_uncalled_strata.csv`: `n_uncalled` (every U read in the stratum), `n_reads` (the BLAST population),
`n_sampled`, `n_searched`, `n_failed` and the guard thresholds. Only sampled reads get BLAST results, even if another
method's search also covered them, so the sample's weights hold.

### Annotation class of the human alignments

With `--annotation`, from `--annotation_repeatmasker` (T2T-CHM13 RepeatMasker, `.out`, or a BED with the class/family
in column 4) and `--annotation_censat` (Cen/Sat BED), `annotation_classes` (`bin/annotation_class.py prepare`) builds one set of
non-overlapping intervals per class, with priority where annotations overlap:

- `satellite`: every Cen/Sat interval (satellite arrays, HORs, centromeric transitions), and RepeatMasker `Satellite/*`;
- `simple_repeat`: RepeatMasker `Simple_repeat` and `Low_complexity`;
- `other_repeat`: any other RepeatMasker class (LINE, SINE, LTR, DNA, rRNA, Unknown, ...);
- `unique`: none of these.

By default both are the published T2T-CHM13 v2.0 files (`chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.out`, 510 MB, and
`chm13v2.0_censat_v2.1.bed`), downloaded once into `<store_dir>/t2t_annotation/` (see "Paper inputs downloaded by the
pipeline"); a local path is used as it is, and on its own turns the annotation on.

Chromosome names may be `chr1` or the reference's accessions. The genome background is
`<outdir>/annotation/annotation_background.tsv` (`class`, `bases`, `fraction` of the human contigs of `--ref_bed`). Every
per-read table with alignments (`*_full`, `*_leaks`, `<sample>_truth_check`, `*_uncalled`) gets `annot_class`, the class
with the most bases of the best human alignment's reference span (`human_aln_pos` to `human_aln_end`), and
`annot_satellite_prop`, `annot_simple_repeat_prop`, `annot_other_repeat_prop`, the fraction of the span in each (unique
is the rest). Empty without a human alignment or without annotation inputs. `human_aln_end` and `nonhuman_aln_end` (the
1-based last reference base of the alignment) are new alignment columns.

### Donor-distinguishing sites

This part is specific to samples sequenced from HPRC donors, so it is its own workflow (`workflows/hprc_donors.nf`), run
after the general evaluation with `--hprc_donors` (each sample's two HPRC release 2 haplotype assemblies downloaded from
`--donor_assembly_index`; see "Paper inputs downloaded by the pipeline"), or with `--donor_assemblies` (your own CSV `sample_id,hap1,hap2`: each
donor's two haplotype assemblies, FASTA, may be gzipped), samples not listed being skipped, the reads a method may release are compared with their donor's genome
(`bin/donor_sites.py`). The reads are every method's BLAST candidates in the sample (kept, with a human or `both`
alignment, or none with `--blast_unmapped`), each once. They are aligned with minimap2 (`--cs`, primary only) to T2T
(the mapping index) and to each haplotype. The donor alignment is the primary alignment to
the haplotype with the higher alignment score. With the read's own bases as the common frame, a **donor-distinguishing
site** is a read base that is a substitution against the reference (read != reference) and a match against the donor
(read == donor). A sequencing error differs from both and is not counted; indels are left out, as most nanopore errors
are indels. The sites are in T2T-CHM13 coordinates only; the population context (the donor's HPRC CHM13 graph-VCF
variants and their allele frequencies) is joined afterwards by `analysis/identifying_content.py`.
`<sample>/<sample>_donor_sites.parquet`, one row per read:

| Column | Meaning |
| --- | --- |
| `read_id`, `sample_id`, `kept_by` | the methods that kept the read, comma-separated |
| `read_length`, `read_mean_q`, `passes_filter` | as in the other tables |
| `t2t_aln`, `t2t_aln_identity` | the primary T2T alignment (`chr:pos`) and its identity |
| `donor_hap`, `donor_aln_identity` | the haplotype aligned to (`hap1`/`hap2`) and its identity |
| `n_compared_t2t`, `n_ref_diff_t2t`, `n_donor_sites_t2t` | read bases aligned in both alignments; of those, substitutions against T2T; and donor-distinguishing sites |
| `donor_sites_t2t` | the sites, `chr:pos:ref>alt;...` (1-based reference coordinate, reference base, read base, on the reference's forward strand) |

For read pairs the counts of both mates are summed under the pair id. The SAM files are in `<sample>/mapped/` as
`<sample>.{t2t,hap1,hap2}.donor.sam`. Each haplotype is indexed on the fly (a few minutes and ~10-15 GB per haplotype for nanopore).

### Paper inputs downloaded by the pipeline

The paper's other inputs are fetched by the pipeline the first time they are needed, like the nohuman indexes. General
reference inputs (the T2T annotation, usable with any dataset) are in `modules/downloads.nf`; the HPRC donor inputs
(assemblies, SNVs, allele frequencies) only in the HPRC donor workflow (`workflows/hprc_donors.nf`, `--hprc_donors`).
Each is one task per file, kept in `--store_dir` (`storeDir`, so a later run with the same `--store_dir` skips
it), md5-checked where an md5 is published. Each takes a local path instead, which is used as it is. The download tasks
need internet access. `bin/fetch.py` writes `<file>.part` and renames it only when complete and checked, so a failed
download fails its task and stores nothing; `-resume` retries it. At most `--max_downloads` (4) run at once.

| Input | Option (local alternative) | Stored in | md5 |
| --- | --- | --- | --- |
| T2T RepeatMasker `.out` and Cen/Sat BED | `--annotation` (`--annotation_repeatmasker`, `--annotation_censat` paths) | `<store_dir>/t2t_annotation/` | none published |
| donor assemblies, both haplotypes of the run's samples | `--hprc_donors`, `--donor_assembly_index` (`--donor_assemblies` CSV) | `<store_dir>/hprc_assemblies/<sample>/` | each assembly's `.md5` file |
| donor SNVs from the HPRC release 2 MC v2.1 CHM13 VCF | `--hprc_vcf` URL (a local copy) | `<store_dir>/hprc_vcf/` (the VCF, 2.5 GB, once), `<store_dir>/donor_variants/<vcf>/<sample>/` | none published: the md5s recorded in `resources/download_md5s.tsv` |
| allele frequencies: 1000 Genomes CHM13v2.0 (24 VCFs) or gnomAD | `--af_source` (`--af_vcfs` glob) | `<store_dir>/allele_freq/<source>/` | gnomAD: Ensembl's md5sum.txt; 1000G: none published, the md5s recorded in `resources/download_md5s.tsv` |

- **Donor assemblies.** `resources/hprc_release2_assemblies.csv` lists both haplotypes of the 30 HPRC release 2 donors
  of `manifests/human_nanopore.csv` (`sample_id`, `haplotype` 1/2, `assembly` URL, `assembly_md5` URL of its md5 file),
  from HPRC's `assemblies_release2_v1.0.index.csv` (hprc_intermediate_assembly `data_tables`), which has the same
  columns and can be given as `--donor_assembly_index` for other samples. Trio-phased haplotype 1 is paternal, 2
  maternal; Hi-C-phased 1 and 2 are hap1 and hap2. Only the run's samples are downloaded (about 0.9 GB per haplotype).
  The CSV the run used is written to `<outdir>/donor_assemblies.csv`.
- **Donor SNVs.** The VCF at `--hprc_vcf` (2.5 GB, with its `.tbi`) is downloaded once into `<store_dir>/hprc_vcf/`,
  and each donor's SNVs are read from that copy, one table per donor:
  `bcftools view -s <donor> -a | bcftools norm -m -any | bcftools view -v snps`. `-a` trims the alleles the donor
  lacks and multiallelic records are split, so an SNV at a multiallelic site is kept (`-m2 -M2` would drop it), and a
  genotype with one missing haplotype (`.|1`, common in this VCF) is kept. Contigs are written as `chr1`..`chrY`. A
  donor missing from the VCF fails the task, and so does a read error or an empty table
  (`bin/check_vcf_query.sh`, below: `bcftools` can die partway through a file and still exit 0). With a local copy
  (`--hprc_vcf <path>`, with its `.tbi`) nothing is downloaded.
- **Allele frequencies.** The frequency VCFs are downloaded once per source. Per donor, only the donor's positions are
  read from them (`bcftools view -R`), multiallelic records split, and the frequency joined to each SNV by
  chrom:pos:ref>alt with contig names compared in one form (RefSeq/GenBank accessions, PanSN, `1`/`chr1`), as `af`
  (`.` where the source has none). `1000g`: ΣAC/ΣAN over AFR, AMR, EAS, EUR and SAS (`AC_<pop>_unrel`,
  `AN_<pop>_unrel`); `gnomad` or `--af_vcfs`: the `--af_tag` INFO field. Cached per donor and source in
  `<store_dir>/donor_variants/<vcf>/<sample>/<source>[_<af_tag>][_<hash of the --af_vcfs glob>]/` (the tag only where
  it is read, i.e. not for `1000g`), so another tag or other files are not served old tables.
- **Truncated frequency reads.** A `bcftools`/`tabix` read can die partway through a file, print `BCF read error` to
  stderr and still **exit 0**, leaving a short result; because a position with no frequency is written as `.`, a
  truncated read is indistinguishable from "this position has no frequency", and `storeDir` would cache the short
  table for every later run. So each frequency VCF is queried on its own and checked against the regions it was asked
  about (`bin/check_vcf_query.sh`). The task fails if: the query exited non-zero; stderr carries a read error
  (`BCF read error`, `truncated`, `[E::`, ...) whatever the exit status; or the result comes back short, measured per
  contig as the share of that contig's requested positions lying at or before the last position the file returned.
  That share must be at least `--af_min_span` (0.9; a contig that returns nothing has a share of 0, so a file that
  answers for none of the contigs it contains fails). Contigs the file does not contain (`tabix -l`) are not counted,
  so a frequency VCF per chromosome is not mistaken for a truncated one. A failed query is retried up to 3 times
  before the task fails, as the failures seen were transient. `--af_min_span 0` turns the span check off, for
  frequency files that genuinely cover only part of a contig.
- **`<sample>.af_query_counts.tsv`** is written beside the donor's table in the store
  (`<store_dir>/donor_variants/<vcf>/<sample>/<source>.../`), one row per frequency VCF: `file`, `contigs_queried`,
  `regions_requested`, `positions_returned`, `min_span`, `attempt`, `status` (`ok`, `no_regions` or `failed`) and the
  reason. It is in the store rather than in `<outdir>` because the store is where a short table would be cached and
  reused: the counts stay with the table they describe, and a cached result can be audited later without re-running
  anything. **Tables stored before this check existed carry no such file**, and a table short for this reason cannot
  be told from one with genuinely unknown frequencies. To check one, delete that `<source>` folder from the store and
  let a run rebuild it (the new run checks every file), or look at where the known frequencies stop: in
  `<outdir>/donor_variants/<sample>.tsv.gz` (chrom, pos, ref, alt, gt, af) a truncated read shows as a chromosome
  whose rows have `af` only up to some early position and `.` from there on, while other donors from the same source
  carry frequencies across the whole chromosome.
- **md5s.** Neither HPRC nor the 1000 Genomes CHM13 folder publishes md5s, so `resources/download_md5s.tsv` records
  those of the copies the paper used (`name<TAB>md5`; its header says how to make the lines from a store directory). A
  later download is checked against them; a file not listed is downloaded unchecked, with a warning.
- `<outdir>/donor_variants/<sample>.tsv.gz` (no header: chrom, pos, ref, alt, gt, af) is copied out of the store on every
  run, for `analysis/identifying_content.py --donor_variants_dir <outdir>/donor_variants` (no `--af_table` needed).

**Variant positions the residue spans.** The frequency VCFs are also enough on their own, without any donor data:
`analysis/variant_sites.py` intersects each released read's human alignment span (`human_aln_ref`, `human_aln_pos` to
`human_aln_end` of the per-read tables) with the variant positions of a frequency table, and counts the distinct
positions per sample and method, split rare / low frequency / common / unknown, with `expected_log10_lr` over them.
It writes `variant_sites_per_sample.tsv`, `variant_sites_pooled.tsv` and `variant_sites_reads.tsv.gz` (per read), and
`identifying_content.py --variant_sites` folds the per-read table into its own tables. This is a count rather than an
estimate of aligned bases over a constant, and it is correct for the donor's ancestry and for the region by
construction. It needs no pipeline rerun: it reads published tables and the frequency VCFs the run already
downloaded. A read with no human alignment spans nothing and is counted apart from a read that spans no variant; a
read whose alignment is split counts only its best piece, which the per-read tables record. A spanned position is an
opportunity, not a genotype. See `analysis/paper_scores.md` for the commands.

### Reads kept for a closer look

With `--publish_reads` (the default) the reads each method calls microbial are copied to
`<outdir>/<sample>/reads/<sample>_<method>_microbial[_1|_2].fastq.gz`. charon does not extract the reads it leaves unclassified,
so for charon these are taken from the input by name (the rows with status `U` in its report) and written as
`<sample>_<method>_unclassified*.fastq.gz`. With `--map_unclassified` (the default) they are also mapped to the reference
(`<sample>/mapped/<sample>.<method>.unclassified.sam`) and summarised per read in `<sample>_<method>_unclassified_alignments.csv.gz`.
These extra steps ignore failures, so they cannot stop a sample.

**The reads a method calls host are not kept.** They are nearly a copy of the input, and with five or six methods per
sample they dominated the work directory: a 30-sample nanopore run reached 14 TB and filled its disk, because nothing
in a Nextflow work directory is freed until the run ends. Nothing downstream needs them in full. Each method's own
task therefore writes them, takes what is needed and deletes them (`host_reduce` in `modules/utils.nf`), leaving
`<sample>_<method>_host_ids.txt` (the read ids, which become the `human` rows of the classification report) and, with
`--evaluate_host`, `<sample>_<method>_host_sample*.fq`, the sample of `--host_eval_reads` reads that is mapped. Peak
disk during one such task is unchanged; what goes is the copy that used to be held for the rest of the run. The
sample is drawn with the same command as before (`seqkit sample -2 -s <--shuffle_seed> -n <--host_eval_reads>`, the
same seed for both files of a pair), so a seed draws the same reads as it did when sampling was a separate step, but
it now runs in the method's own container: with `--evaluate_host` each method container needs seqkit, at 2.14.0 for
the draw to match (another version may draw other reads), and a task whose container lacks it stops with a message
saying so. Without `--evaluate_host` seqkit is not needed. The reads a method calls microbial are unaffected
and are still published with `--publish_reads`.

The mapping columns of the full and leak tables also say where the aligned part of a read is (`query_start`, `query_end`,
in the read as sequenced), `mapq`, `strand`, how many supplementary alignments the read has (`n_supplementary`) and how much of the
read they cover (`supp_aligned_length`), and `total_aligned_prop`, the fraction of the read covered by the primary and
supplementary alignments together. A long read with only a short human piece is then visible as such (chimera or repeat).

A read counts as human (host mapping, leak tier 2) only if it maps to a contig listed in `--ref_bed` (default
`resources/T2T_ref.bed`, the T2T chromosomes and mitochondrion). Anything else in `--refs` (EBV, fungi, Mycoplasma, or a
contaminant you add) is not human, with nothing else to configure. `ref_name` in the tables is `chr1`..`chrY`, `chrM`, `EBV` or
`non-human`.

Per sample and classifier the pipeline writes `*_calls.parquet` (every read and its classification) and `*_leaks.parquet`
(every read called microbial, with features, mapping, BLAST and tier columns). If `pyarrow` is not in the container, gzipped
CSV is written instead. Run time and peak memory per process are in `execution_trace.txt`; each task's tag is
`<sample> <method>`, so the methods that share a process (the full and host-only Charon indexes, deacon's two settings)
are told apart, and `analysis/resources.py` summarises them per method.

## Classifiers compared

`--charon`, `--deacon` and `--nohuman` each run one tool with its default settings, except that nohuman uses the
HPRC release 1 index (`--nohuman_db_version HPRC.r1`, not nohuman's own default `HPRC.r2`): release 2 contains every one
of the 30 HPRC evaluation donors, release 1 only a few (see the paper notes), and deacon's `panhuman-1` index is also
built from HPRC release 1 (Year 1). `--nohuman_r2` runs nohuman again with `--nohuman_r2_db_version` (default `HPRC.r2`)
as a separate method, `nohuman_r2`, for the donor-in-index test. Each index version is downloaded by nohuman itself
(`nohuman --download --db-version <version>`, which checks the manifest's md5) the first time it is needed, into
`<store_dir>/nohuman/<version>/nohuman_<version>.idx/<version>/`, and later runs with the same `--store_dir` reuse it.
Runs select the version with `--db-version`. `--nohuman_index` / `--nohuman_r2_index` give an existing database
instead (the Kraken2 directory itself, or a `--db` root nohuman downloaded into, whose newest installed version nohuman
then uses), and that method downloads nothing. `--deacon_sensitive` runs deacon again as a
separate comparator (named `deacon_sensitive` in all outputs) with its high sensitivity settings, an absolute threshold of 1 and
no relative threshold (`-a 1 -r 0`). nohuman has no equivalent mode.

Charon's own defaults apply, which differ for single-end and paired reads. `--charon_args` passes extra options to
`charon dehost`, e.g. `--charon_args "--confidence 10"`, for both charon runs.

`--charon_host_only` runs charon again with an index of the host only (`--db_host_only`, by default the prebuilt
`charon_big_host_only` index for `--read_type`, fetched from Zenodo), and it is named `charon_host_only` in all outputs.
From Charon v1.1.9 a read is called host, called not host (`non_host`, only when the evidence supports it; these are
the reads kept and counted as microbial), or left unclassified, as with the full index. Up to v1.1.8 every read not
called host was unclassified and kept; `evaluate.py` reads only the v1.1.9 form, so the pipeline needs v1.1.9 or later.

Charon v1.1.9 also measures a read's mean quality as the Phred score of its mean error probability (the same as
`--min_eval_qual`), with a default `--min_quality` of 7; earlier versions took the arithmetic mean of the Phred scores
(default minimum 15), about 14 higher on nanopore reads, so their quality columns are not comparable.

The default `--charon_container` is v1.2.0, which adds a low-complexity guard: a read with gzip compression below
`--low_complexity_compression` (0.25; 0.3 for pairs) is called non-host only if at least `--low_complexity_unique_prop`
(0.3) of its k-mers are unique to the non-host category, and is otherwise left unclassified. It catches long AT-rich human
repeats that were called microbial. Give those options in `--charon_args` to change them (`--low_complexity_compression 0`
for the v1.1.9 behaviour). The host-only run uses the same image, and the guard does not apply to it.
The host-only index should be built from the same host sequences and k-mer settings as the full index, so that the only difference
between the two is the microbial category.
