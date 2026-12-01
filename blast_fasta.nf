#!/usr/bin/env nextflow

/*
 * Run the pipeline's BLAST step (modules/blast.nf) on FASTA files of your choice, with the same searches, settings and
 * cache as a full run, e.g. to check reads the leak tiers do not reach. --fasta_csv is sample,label,fasta (a header
 * line, then one row per file); results go to <outdir>/<sample>/blast/<sample>.<label>.results_blastn.txt, in the
 * format bin/evaluate.py reads. The BLAST options (--blast_db, --blast_human_db, --read_type, ...) are the pipeline's.
 *
 *   nextflow run blast_fasta.nf -profile docker --fasta_csv queries.csv --blast_db /db/blast/core_nt --outdir out
 */

include { blast } from './modules/blast'

workflow {
    if (!params.fasta_csv)
        error "Give --fasta_csv: sample,label,fasta"
    channel.fromPath(params.fasta_csv, checkIfExists: true)
        .splitCsv(header: true)
        .map{ row -> [row.sample, row.label, file(row.fasta, checkIfExists: true)] }
        .set{ queries }
    blast(queries, channel.empty())
}
