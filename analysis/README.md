# Analysis scripts

Run these after the pipeline, on its `--outdir`, in the conda environment from `environment.yml`. Pool one read type
per run (nanopore or illumina). They read the per-sample tables as Parquet or gzipped CSV, whichever the run wrote
(`tables.py`).

| Question | Script | What it does |
| --- | --- | --- |
| How much does each method leak, over all samples, and how sure is that? | `combine_summaries.py` | Stacks the per-sample summaries (`per_sample.tsv`, one row per sample and method) and pools them per method (`method_totals.tsv`), for all reads and for the reads passing the evaluation filter: counts, leak rates per million reads and per kept read with 95% Wilson intervals, and the per-sample median and range. If a method has no summary for a sample that another method has (a failed task the run ignored), it warns and lists them in `missing.tsv`, as those methods are then pooled over different samples. |
| With known truth (Hall et al.): how much human does each method really keep, and how much microbial? | `score_truth.py` | Joins each method's per-read calls to a read2truth table or to simulated read headers: human reads kept (true leakage, including reads that do not map) and microbial reads kept (recall), with 95% Wilson intervals, per truth class and, with `--by_source`, per source. |
| With known truth: would BLAST find the human reads that do not map? | `unmapped_human_reads.py` | `extract` writes the truly human reads each classifier called microbial that do not map to the reference (so BLAST never saw them) as FASTA, with a `--fasta_csv` for `main.nf` (which then runs only the BLAST step); `score` counts how many of them BLAST then finds human (tier 3 and tier 4 thresholds). See its `--help`. |
| Where in the genome do leaks come from? | `leak_regions.py` | The reads at leak tier 2 or above (`--min_tier 3` for BLAST-confirmed) from the per-read leak tables: per-read, per-locus and per-bin tables, and where each method's kept reads map. |
| | `plot_leak_ideogram.py` | One figure per chromosome (chr1-22, X, Y, M) and a PDF: repeat-content and gene tracks, CenSat/rDNA and segdups, then a read-density heatmap per classifier. Also writes `enrichment.tsv`. Input: `leak_reads.tsv`. |
| | `plot_leak_by_chromosome.py` | Leaked reads per chromosome for each classifier, raw and per 100 Mb, with a chi-square test against length-proportional spread. Input: `leak_reads.tsv`. |
| Paper Figure 3: where the residue comes from | `plot_figure3_residue.py` | Per-sample possible-human and strong-human leaks at Q10 for Charon, deacon and nohuman; R10 leaks against removed reads by quality, R9 2021 by length; a per-sample table at Q7 and Q10 with leaks per million. Chemistry groups from the manifest (`chemistry_groups.py`). |
| Extended Data: every leak from modern data | `plot_ed_modern_leaks.py` | Every possible-human read any classifier releases at Q10 from R10 and the R9 runs after 2021, one row per read: classifiers, length, quality, compression, locus, repeat class, evidence. Needs `--annotation` (from `bin/annotation_class.py prepare`) unless the run had `--annotation`. |
| Extended Data: which score makes the best dial? | `plot_ed_sweep_comparison.py` | Charon's confidence, the human-minus-microbial unique k-mer proportion and p(human), swept over the same released reads: where each lands on the trade-off axes, and what a given reduction in human reads released costs in microbial sequence. |
| Does the score carry the signal, or the k-mer evidence? | `score_separability.py` | AUC and tail leakage for each per-read score on one dataset with truth, from charon.out so that held-back reads are included. The companion that keeps the dial comparison from being over-read: AUC saturates above 0.999 for every score. |
| Replicate mixtures with a real tail | `modules/mixtures.nf`, `bin/subsample_reads.py`, `bin/drop_contaminants.py`, `bin/mix_reads.py` | Builds metagenomes from real HPRC reads across all three chemistries against a half-real, half-simulated microbial background. Truth is by construction and is written in Hall's read2truth format, so `score_hall_truth.py` scores the output unchanged. |
| Result 5: what each method costs on known truth | `score_hall_truth.py` | Human reads leaked and microbial reads kept by each method on the Hall ONT datasets, from read2truth (artificial) and the Badread headers (simulated), unfiltered and at the paper's quality filters. Truth-based, so the `blast_complete` flags do not affect it. |
| Paper Figure 1: the headline counts | `plot_figure1_headline.py` | The three data panels of Figure 1: b, per-sample released counts by method with both bounds (possible human, and confirmed human as the lower bound), samples blocked by chemistry; c, pooled rates per million with Wilson intervals, which behave at zero; d, the composition of what each method releases, so the categories reward correct calls and not only penalise leaks. Panel a is a schematic and is not drawn. |
| Can any released position be genotyped? | `plot_leak_depth.py` | Per-base depth of each method's residue by sweep line, at one or more quality floors: the deepest position per sample and method, and which of them reach the depth a genotype needs. Writes a table. |
| Paper Figure 4: how identifying is the residue? | `plot_figure4_identifiability.py` | Two panels: a, per-base coverage of the mitochondrion, the only place any method reaches genotyping depth (deacon, R9 2021, with its unfiltered R10 mitogenome behind it); b, nuclear aligned bases released per sample by method and chemistry, all repeats included, with an indicative marker band. Writes a per-sample table. |
| Paper Figure 5a0: what raising the threshold costs | `plot_figure5_tradeoff.py` | HPRC possible-human reads per million against Hall microbial recall, swept over Charon's confidence threshold from the default upward. Hall truth is decoded from the Badread headers. Needs both run directories. |
| How long does each method take, and how much memory? | `resources.py` | From `execution_trace.txt`: per method, the median and maximum wall time, CPU use and peak memory per sample (`method_resources.tsv`). |
| | `run_hall.sh` | Runs the pipeline on the Hall et al. datasets (`manifests/hall_ont.csv`, `manifests/hall_illumina.csv`), as in our analysis (without read complexity), with the truth check for the samples with a truth table (`TRUTH_*`). |
| | `run_hprc.sh` | Runs the pipeline on the HPRC human samples (`manifests/human_nanopore*.csv`, `manifests/human_illumina_paired.csv`), with BLAST against `core_nt` and `human_genome`, `nohuman_r2`, `--annotation` and `--hprc_donors`; and tier 1a (kept reads which map nowhere BLASTed; `BLAST_UNMAPPED=false` turns it off; `run_hall.sh` leaves it off, as most Hall kept reads are truly microbial). |

```
analysis/combine_summaries.py --outdir out --results results/summary
analysis/score_truth.py --outdir out --samples artificial_ont --classifiers charon charon_host_only deacon nohuman \
    --truth_tsv read2truth.ont.tsv --by_source --results results/truth
analysis/resources.py --trace out/pipeline_info/*/execution_trace.txt --results results/resources
analysis/leak_regions.py --outdir out --samples S1 S2 --classifiers charon deacon deacon_sensitive nohuman
analysis/plot_leak_ideogram.py --reads results/leak_regions/leak_reads.tsv --samples S1 S2 \
    --classifiers charon deacon deacon_sensitive nohuman --annotations resources/annotations --outdir results/ideogram
analysis/plot_leak_by_chromosome.py --reads results/leak_regions/leak_reads.tsv --samples S1 S2 \
    --classifiers charon deacon deacon_sensitive nohuman -o results/by_chromosome.png
```

On HPRC samples every read is human, so everything a method keeps is a leak except reads from real non-human sequence:
EBV in particular, as the HPRC cell lines are EBV-transformed (`leak_regions.py` reports where the kept reads map). The
leak tiers then grade how confidently a kept read is shown to be human; tier 1 minus the EBV and other non-human reads is
the upper bound.

The Charon threshold sweep scripts (`charon_param_sweep.py`, `compare_param_sweeps.py`) were removed once the sweep was
finished; they are in the git history, and `score_truth.py` now scores every method against truth.
`compare_common.py` was removed too: the summary's `_pass` columns compare the methods on the same reads.

`--ref_bed` (default `resources/T2T_ref.bed`) gives the chromosome lengths. The human mitochondrion is the contig
`JAGYVL020000058.1` in the default references and is plotted as chrM.

## Annotation files (downloaded on first use)

`plot_leak_ideogram.py` reads these from `--annotations` (default `resources/annotations/`). Any that are missing are
downloaded there the first time it runs (about 215 MB) and checked against the md5 checksums UCSC publishes in the hub's
`md5sum.txt`; a file whose checksum does not match is not kept. With `--no_download` it uses only the files already
there and skips the tracks whose files are missing (`GCA_009914755.4.chromAlias.txt` is always needed). All come from the UCSC hub for T2T-CHM13v2.0,
`https://hgdownload.soe.ucsc.edu/hubs/GCA/009/914/755/GCA_009914755.4/`:

| File | Path under the hub URL |
| --- | --- |
| `GCA_009914755.4.chromAlias.txt` | `GCA_009914755.4.chromAlias.txt` |
| `t2t_censat_CHM13v2.0_trackv2.0.10col.bed` | `bbi/GCA_009914755.4_T2T-CHM13v2.0.censat/` |
| `chm13v1.1.rdna_model.bed` | `bbi/GCA_009914755.4_T2T-CHM13v2.0.rdnaModel/` |
| `T2T-CHM13v2.SDs.bed.gz` | `bbi/GCA_009914755.4_T2T-CHM13v2.0.sedefSegDups/` |
| `chm13v2.0_rmsk.out.gz` (RepeatMasker, 177 MB) | `bbi/GCA_009914755.4_T2T-CHM13v2.0.t2tRepeatMasker/` |
| `GCF_009914755.1_T2T-CHM13v2.0.110.20220412.ncbiRefSeq.gtf.gz` | `genes/` |
