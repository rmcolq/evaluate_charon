#!/usr/bin/env nextflow
/*
 * Further investigation of the reads for the paper (modules/evaluate_dehosting.nf runs these):
 * - Charon's uncalled reads: the strata of their BLAST sample, and their per-read table (bin/uncalled.py);
 * - the annotation class of T2T (RepeatMasker, Cen/Sat) for each read's human alignment (bin/annotation_class.py).
 * The HPRC donor-distinguishing sites are in modules/hprc_donors.nf (workflows/hprc_donors.nf, --hprc_donors).
 */
include { minimap2_preset; tool_version; charon_guard_args; paired_input; blast_min_cov; blast_min_pident } from './utils'

// The uncalled reads of a Charon report that pass the evaluation filter, each with its stratum (confidence band x
// uncalled reason), for the BLAST sample (pool_blast_queries.py --preset_strata). Named <sample>.<label>.strata.tsv.
process uncalled_strata {

    label "process_single"
    tag "${unique_id} ${method}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), val(method), path(report), path(read_quals)

    output:
    path("${unique_id}.${method}_uncalled.strata.tsv")

    script:
    """
    uncalled.py strata --report ${report} --classifier ${method} --read_quals ${read_quals} \
      --min_eval_qual ${params.min_eval_qual} --min_eval_length ${params.min_eval_length} \
      ${charon_guard_args()} ${paired_input() ? "--paired" : ""} --out ${unique_id}.${method}_uncalled.strata.tsv
    """

    stub:
    """
    touch ${unique_id}.${method}_uncalled.strata.tsv
    """
}

// The per-read table of a Charon method's uncalled reads: scores, uncalled reason, mapping, BLAST (sampled reads)
process uncalled_table {

    label "process_low"
    tag "${unique_id} ${method}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), val(method), path(report), path(sam), path(blast_result), path(read_quals)
    path(ref_bed)
    path(annotation_classes)

    output:
    path "${unique_id}_${method}_uncalled.*"
    path "${unique_id}_${method}_uncalled_strata.csv"

    script:
    """
    uncalled.py table --sample ${unique_id} --classifier ${method} --report ${report} --sam ${sam} \
      --blast_result ${blast_result} --read_quals ${read_quals} --ref_bed ${ref_bed} \
      ${annotation_classes.name == "NO_FILE" ? "" : "--annotation_classes ${annotation_classes}"} \
      ${params.blast_nonhuman ? "--blast_nonhuman" : ""} ${params.blast_unmapped ? "--blast_unmapped" : ""} \
      --min_blast_cov ${blast_min_cov()} --min_blast_pident ${blast_min_pident()} --bitscore_ratio ${params.blast_bitscore_ratio} \
      --min_aligned_prop ${params.leak_min_aligned_prop} --min_mapq ${params.leak_min_mapq} \
      --min_eval_qual ${params.min_eval_qual} --min_eval_length ${params.min_eval_length} \
      ${charon_guard_args()} ${paired_input() ? "--paired" : ""} --prefix ${unique_id}_${method}_uncalled
    """

    stub:
    """
    printf 'read_id\\n' | gzip > ${unique_id}_${method}_uncalled.csv.gz
    printf 'sample_id,classifier,stratum,n_uncalled,n_reads,n_sampled,n_searched,n_failed,guard_compression,guard_unique_prop\\n' > ${unique_id}_${method}_uncalled_strata.csv
    """
}

// The annotation classes of T2T, non-overlapping (satellite > simple_repeat > other_repeat), and the genome background
process annotation_classes {

    label "process_low"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    path(repeatmasker, stageAs: "repeatmasker/*")
    path(censat, stageAs: "censat/*")
    path(ref_bed)

    output:
    path("annotation_classes.tsv.gz"), emit: classes
    path("annotation_background.tsv"), emit: background

    script:
    """
    annotation_class.py prepare --repeatmasker ${repeatmasker} --censat ${censat} --ref_bed ${ref_bed} \
      --out annotation_classes.tsv.gz --background annotation_background.tsv
    """

    stub:
    """
    printf 'chrom\\tstart\\tend\\tclass\\n' | gzip > annotation_classes.tsv.gz
    printf 'class\\tbases\\tfraction\\n' > annotation_background.tsv
    """
}
