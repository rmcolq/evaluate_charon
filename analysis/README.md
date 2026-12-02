# Analysis scripts

Run these after the pipeline, on its `--outdir`, in the conda environment from `environment.yml`. Pool one read type
per run (nanopore or illumina).

| Script | What it does |
| --- | --- |
| `run_hall.sh` | Runs the pipeline on the Hall et al. datasets (`manifests/hall_ont.csv`, `manifests/hall_illumina.csv`), as in our analysis. |
| `leak_regions.py` | Positions of microbial-called reads that map to the human reference (from `<sample>/mapped/*.microbial.sam`): per-read, per-locus, per-bin tables and a summary. |
| `compare_common.py` | Host / microbial / unclassified calls on the reads every classifier processed, with 95% Wilson intervals. Reports reads Charon filtered out (below its min quality / length) separately. |
| `plot_leak_ideogram.py` | One figure per chromosome (chr1-22, X, Y, M) and a PDF: repeat-content and gene tracks, CenSat/rDNA and segdups, then a read-density heatmap per classifier. Also writes `enrichment.tsv`. |
| `unmapped_human_reads.py` | Where there is a truth table (Hall et al.): `extract` writes the truly human reads each classifier called microbial that do not map to the reference (so BLAST never saw them) as FASTA, with a `--fasta_csv` for `main.nf` (which then runs only the BLAST step); `score` counts how many of them BLAST then finds human (tier 3 and tier 4 thresholds). See its `--help`. |
| `plot_leak_by_chromosome.py` | Leaked reads per chromosome for each classifier, raw and per 100 Mb, with a chi-square test against length-proportional spread. |

```
analysis/leak_regions.py --outdir out --samples S1 S2 --classifiers charon deacon deacon_sensitive nohuman
analysis/compare_common.py --outdir out --samples S1 S2 --classifiers charon deacon deacon_sensitive nohuman
analysis/plot_leak_ideogram.py --reads results/leak_regions/leak_reads.tsv --samples S1 S2 \
    --classifiers charon deacon deacon_sensitive nohuman --annotations resources/annotations --outdir results/ideogram
analysis/plot_leak_by_chromosome.py --reads results/leak_regions/leak_reads.tsv --samples S1 S2 \
    --classifiers charon deacon deacon_sensitive nohuman -o results/by_chromosome.png
```

The Charon threshold sweep scripts (`charon_param_sweep.py`, `compare_param_sweeps.py`) were removed once the sweep was
finished; they are in the git history.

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
