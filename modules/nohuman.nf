#!/usr/bin/env nextflow
include { is_paired; tool_version } from '../modules/utils'

process download_nohuman_index {
    label "process_single"
    storeDir "${params.store_dir}/nohuman/"
    container 'community.wave.seqera.io/library/nohuman:0.5.1--69df84d3602dde50'
    maxForks 1

    output:
        path("*.idx")

    script:
    """
    nohuman --download --db-version HPRC.r2 --db nohuman_v0.5.1.idx
    """

    stub:
    """
    touch nohuman_v0.5.1.idx
    """
}

process run_nohuman {

    label "process_medium_plus_mem"
    tag "${unique_id}"
    label "process_long"
    container 'community.wave.seqera.io/library/nohuman:0.5.1--69df84d3602dde50'

    input:
    tuple val(unique_id), path(fastq)
    path(nohuman_index)

    output:
    tuple val(unique_id), val("nohuman"), path("${nohuman_out(unique_id, 'microbial', fastq)}"), path("${nohuman_out(unique_id, 'human', fastq)}"), emit: classified
    tuple val("${task.process}"), val('nohuman'), eval(tool_version('nohuman --version | cut -d" " -f2')), topic: versions

    script:
    """
    nohuman --db ${nohuman_index} -t ${task.cpus} ${nohuman_output_args(unique_id, 'microbial', fastq)} ${fastq}
    nohuman --human --db ${nohuman_index} -t ${task.cpus} ${nohuman_output_args(unique_id, 'human', fastq)} ${fastq}
    """

    stub:
    def suffixes = is_paired(fastq) ? ["_1", "_2"] : [""]
    def outs = ["microbial", "human"].collectMany{ category -> suffixes.collect{ s -> "nohuman_${unique_id}_${category}${s}.fq.gz" } }
    """
    ${outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    """
}

def nohuman_output_args(unique_id, category, reads) {
    return is_paired(reads) ?
        "--out1 nohuman_${unique_id}_${category}_1.fq.gz --out2 nohuman_${unique_id}_${category}_2.fq.gz" :
        "-o nohuman_${unique_id}_${category}.fq.gz"
}

def nohuman_out(unique_id, category, reads) {
    return is_paired(reads) ? "nohuman_${unique_id}_${category}_?.fq.gz" : "nohuman_${unique_id}_${category}.fq.gz"
}

// nohuman, emitting [id, "nohuman", kept reads, host reads]
workflow nohuman {
    take:
        fastq_ch

    main:
        download_nohuman_index()
        run_nohuman(fastq_ch, download_nohuman_index.out)

    emit:
        run_nohuman.out.classified
}
