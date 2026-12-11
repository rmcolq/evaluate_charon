#!/usr/bin/env nextflow
include { is_paired; tool_version } from '../modules/utils'

// nohuman's index of one database version (nohuman --list-db-versions: HPRC.r1, HPRC.r2), downloaded once into
// <store_dir>/nohuman/<version>/
process download_nohuman_index {
    label "process_single"
    storeDir { "${params.store_dir}/nohuman/${version}" }
    container 'community.wave.seqera.io/library/nohuman:0.5.1--69df84d3602dde50'
    maxForks 1

    input:
        val(version)

    output:
        tuple val(version), path("nohuman_${version}.idx")

    script:
    """
    nohuman --download --db-version ${version} --db nohuman_${version}.idx
    """

    stub:
    """
    touch nohuman_${version}.idx
    """
}

process run_nohuman {

    label "process_medium_plus_mem"
    tag "${unique_id} ${name}"
    label "process_long"
    container 'community.wave.seqera.io/library/nohuman:0.5.1--69df84d3602dde50'

    input:
    tuple val(unique_id), path(fastq), val(name), path(nohuman_index)

    output:
    tuple val(unique_id), val(name), path("${nohuman_out(name, unique_id, 'microbial', fastq)}"), path("${nohuman_out(name, unique_id, 'human', fastq)}"), emit: classified
    tuple val("${task.process}"), val('nohuman'), eval(tool_version('nohuman --version | cut -d" " -f2')), topic: versions

    script:
    """
    nohuman --db ${nohuman_index} -t ${task.cpus} ${nohuman_output_args(name, unique_id, 'microbial', fastq)} ${fastq}
    nohuman --human --db ${nohuman_index} -t ${task.cpus} ${nohuman_output_args(name, unique_id, 'human', fastq)} ${fastq}
    """

    stub:
    def suffixes = is_paired(fastq) ? ["_1", "_2"] : [""]
    def outs = ["microbial", "human"].collectMany{ category -> suffixes.collect{ s -> "${name}_${unique_id}_${category}${s}.fq.gz" } }
    """
    ${outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    """
}

def nohuman_output_args(name, unique_id, category, reads) {
    return is_paired(reads) ?
        "--out1 ${name}_${unique_id}_${category}_1.fq.gz --out2 ${name}_${unique_id}_${category}_2.fq.gz" :
        "-o ${name}_${unique_id}_${category}.fq.gz"
}

def nohuman_out(name, unique_id, category, reads) {
    return is_paired(reads) ? "${name}_${unique_id}_${category}_?.fq.gz" : "${name}_${unique_id}_${category}.fq.gz"
}

// nohuman with each index asked for: --nohuman_db_version (default HPRC.r1, the main comparison) as "nohuman", and
// --nohuman_r2_db_version (HPRC.r2, which holds every evaluation donor) as "nohuman_r2" with --nohuman_r2. Emits
// [id, method, kept reads, host reads].
workflow nohuman {
    take:
        fastq_ch

    main:
        def wanted = []
        if (params.nohuman)
            wanted << ["nohuman", params.nohuman_db_version]
        if (params.nohuman_r2)
            wanted << ["nohuman_r2", params.nohuman_r2_db_version]
        download_nohuman_index(channel.fromList(wanted.collect{ w -> w[1] }.unique()))
        indexes = channel.fromList(wanted)
            .combine(download_nohuman_index.out)
            .filter{ _name, version, index_version, _index -> version == index_version }
            .map{ name, _version, _index_version, index -> [name, index] }
        run_nohuman(fastq_ch.combine(indexes))

    emit:
        run_nohuman.out.classified
}
