#!/usr/bin/env nextflow
/*
 * Further investigation of the reads for the paper (modules/evaluate_dehosting.nf runs these):
 * - Charon's uncalled reads: the strata of their BLAST sample, and their per-read table (bin/uncalled.py);
 * - the annotation class of T2T (RepeatMasker, Cen/Sat) for each read's human alignment (bin/annotation_class.py);
 * - donor-distinguishing sites of the kept reads, from their alignment to the donor's assemblies (bin/donor_sites.py).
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

// The kept reads of a sample investigated for donor-distinguishing sites (the BLAST candidates of every method: a human
// alignment, or none with --blast_unmapped), each once, and which methods kept each (read<TAB>method)
process donor_reads {

    label "process_single"
    tag "${unique_id}"
    container "community.wave.seqera.io/library/samtools:1.21--1929a413d00e1d7a"

    input:
    tuple val(unique_id), path(queries, stageAs: "queries/*")

    output:
    tuple val(unique_id), path("${unique_id}.donor_reads.fasta"), path("${unique_id}.kept_by.tsv")

    script:
    // the query files are named <sample>.<method>.query.fasta (extract_microbial_host_hits)
    """
    : > ${unique_id}.kept_by.tsv
    for f in queries/*; do
      method=\$(basename "\$f" .query.fasta)
      method=\${method#${unique_id}.}
      grep '^>' "\$f" | sed 's/^>//; s/[ \\t].*//' | awk -v m="\$method" '{print \$0 "\\t" m}' >> ${unique_id}.kept_by.tsv || true
    done
    cat queries/* | awk '/^>/ {name=\$1; keep=!(name in seen); seen[name]} keep' > ${unique_id}.donor_reads.fasta
    """

    stub:
    """
    touch ${unique_id}.donor_reads.fasta ${unique_id}.kept_by.tsv
    """
}

// The reads aligned (primary only, --cs) to one target: T2T (the mapping index), a donor haplotype or GRCh38
process donor_align {

    label "process_medium"
    tag "${unique_id} ${target_name}"
    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"

    input:
    tuple val(unique_id), path(reads), val(target_name), path(target)

    output:
    tuple val(unique_id), val(target_name), path("${unique_id}.${target_name}.donor.sam")

    script:
    """
    minimap2 -ax ${minimap2_preset()} --cs --secondary=no -t ${task.cpus} ${target} ${reads} --sam-hit-only > ${unique_id}.${target_name}.donor.sam
    """

    stub:
    """
    printf '@HD\\tVN:1.6\\n' > ${unique_id}.${target_name}.donor.sam
    """
}

// <sample>_donor_sites: donor-distinguishing sites of each read against T2T (and GRCh38)
process donor_sites_table {

    label "process_low"
    tag "${unique_id}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), path(kept_by), path(t2t_sam), path(hap1_sam), path(hap2_sam), path(grch38_sam), path(read_quals)
    path(ref_bed)

    output:
    path "${unique_id}_donor_sites.*"

    script:
    """
    donor_sites.py --sample ${unique_id} --t2t_sam ${t2t_sam} --hap1_sam ${hap1_sam} --hap2_sam ${hap2_sam} \
      ${grch38_sam.name == "NO_FILE" ? "" : "--grch38_sam ${grch38_sam}"} --kept_by ${kept_by} \
      --read_quals ${read_quals} --ref_bed ${ref_bed} \
      --min_eval_qual ${params.min_eval_qual} --min_eval_length ${params.min_eval_length} --out ${unique_id}_donor_sites
    """

    stub:
    """
    printf 'read_id\\n' | gzip > ${unique_id}_donor_sites.csv.gz
    """
}
