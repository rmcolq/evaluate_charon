#!/usr/bin/env nextflow

/*
 * The pipeline's BLAST step (modules/blast.nf) on FASTA files of your choice, with the same searches, settings and
 * cache as a full run, e.g. to check reads the leak tiers do not reach. main.nf runs it instead of the pipeline when
 * --fasta_csv is given: sample,label,fasta (a header line, then one row per file). Results go to
 * <outdir>/<sample>/blast/<sample>.<label>.results_blastn.txt, in the format bin/evaluate.py reads. The BLAST options
 * (--blast_db, --blast_human_db, --read_type, ...) are the pipeline's.
 *
 *   nextflow run main.nf -profile docker --fasta_csv queries.csv --blast_db /db/blast/core_nt --outdir out
 */

include { blast } from '../modules/blast'

workflow blast_fasta {
    main:
    channel.fromPath(params.fasta_csv, checkIfExists: true)
        .splitCsv(header: true)
        .map{ row -> [row.sample, row.label, file(row.fasta, checkIfExists: true)] }
        .set{ queries }
    blast(queries, channel.empty(), channel.empty())
}
