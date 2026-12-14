#!/usr/bin/env nextflow
include { is_paired; tool_version } from '../modules/utils'

// deacon's prebuilt index --deacon_index, fetched once into <store_dir>/deacon/<deacon_index>/ (one directory per index,
// so that another --deacon_index is fetched rather than an index already there reused)
process download_deacon_index {
    label "process_single"
    storeDir "${params.store_dir}/deacon/${params.deacon_index}/"
    container 'community.wave.seqera.io/library/deacon:0.20.0--903cc7096f1e9938'
    maxForks 1

    output:
        path("*.idx")

    script:
    """
    # the container has no system certificates
    [ -f /opt/conda/ssl/cacert.pem ] && export SSL_CERT_FILE=/opt/conda/ssl/cacert.pem
    deacon index fetch ${params.deacon_index} -k 31 -w 15
    """

    stub:
    """
    touch ${params.deacon_index}.stub.idx
    """
}

process run_deacon {

    label "process_medium"
    tag "${unique_id} ${name}"
    container 'community.wave.seqera.io/library/deacon:0.20.0--903cc7096f1e9938'

    input:
    tuple val(unique_id), path(fastq), val(name), val(extra_args)
    path(deacon_index)

    output:
    tuple val(unique_id), val(name), path("${deacon_out(name, unique_id, 'microbial', fastq)}"), path("${deacon_out(name, unique_id, 'human', fastq)}"), emit: classified
    tuple val("${task.process}"), val('deacon'), eval(tool_version('deacon --version | cut -d" " -f2')), topic: versions

    script:
    // extra_args go to both calls, so the human and microbial sets are exact complements
    """
    deacon filter ${extra_args} ${deacon_index} ${fastq} ${deacon_output_args(name, unique_id, 'human', fastq)}
    deacon filter -d ${extra_args} ${deacon_index} ${fastq} ${deacon_output_args(name, unique_id, 'microbial', fastq)}
    """

    stub:
    def suffixes = is_paired(fastq) ? ["_1", "_2"] : [""]
    def outs = ["microbial", "human"].collectMany{ category -> suffixes.collect{ s -> "${name}_${unique_id}_${category}${s}.fq.gz" } }
    """
    ${outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    """
}

def deacon_output_args(name, unique_id, category, reads) {
    return is_paired(reads) ?
        "-o ${name}_${unique_id}_${category}_1.fq.gz -O ${name}_${unique_id}_${category}_2.fq.gz" :
        "-o ${name}_${unique_id}_${category}.fq.gz"
}

def deacon_out(name, unique_id, category, reads) {
    return is_paired(reads) ? "${name}_${unique_id}_${category}_?.fq.gz" : "${name}_${unique_id}_${category}.fq.gz"
}

// deacon with each setting asked for: its defaults (--deacon) and its high sensitivity settings, an absolute threshold
// of 1 and no relative threshold (--deacon_sensitive). Emits [id, method, kept reads, host reads].
workflow deacon {
    take:
        fastq_ch

    main:
        def settings = []
        if (params.deacon)
            settings << ["deacon", ""]
        if (params.deacon_sensitive)
            settings << ["deacon_sensitive", "-a 1 -r 0"]
        download_deacon_index()
        run_deacon(fastq_ch.combine(channel.fromList(settings)), download_deacon_index.out)

    emit:
        run_deacon.out.classified
}
