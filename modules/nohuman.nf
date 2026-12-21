#!/usr/bin/env nextflow
include { is_paired; tool_version; resolve_path; host_reduce; host_reduce_glob; host_reduce_stub } from '../modules/utils'

// nohuman's index of one database version (nohuman --list-db-versions: HPRC.r1, HPRC.r2), fetched the first time it is
// needed by nohuman's own download (the URL and md5 of each version are in nohuman's manifest; the md5 is checked) and
// stored in <store_dir>/nohuman/<version>/nohuman_<version>.idx, so later runs reuse it (storeDir: the task is skipped
// when that exists). nohuman installs a version under <--db>/<version>/, with a nohuman-db.toml naming it; runs then
// select it with --db-version.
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
    # in case the container has no system certificates (as deacon's has not)
    [ -f /opt/conda/ssl/cacert.pem ] && export SSL_CERT_FILE=/opt/conda/ssl/cacert.pem
    nohuman --download --db-version ${version} --db nohuman_${version}.idx
    """

    stub:
    """
    mkdir -p nohuman_${version}.idx/${version}
    printf 'version = "${version}"\n' > nohuman_${version}.idx/${version}/nohuman-db.toml
    """
}

process run_nohuman {

    label "process_medium_plus_mem"
    tag "${unique_id} ${name}"
    label "process_long"
    container 'community.wave.seqera.io/library/nohuman:0.5.1--69df84d3602dde50'

    input:
    // db_version: the version to select inside a downloaded index ("" for an index given by path, used as it is)
    tuple val(unique_id), path(fastq), val(name), path(nohuman_index), val(db_version)

    output:
    tuple val(unique_id), val(name), path("${nohuman_out(name, unique_id, 'microbial', fastq)}"), path("${unique_id}_${name}_host_ids.txt"),
          path("${host_reduce_glob("${unique_id}_${name}", fastq)}"), emit: classified
    tuple val("${task.process}"), val('nohuman'), eval(tool_version('nohuman --version | cut -d" " -f2')), topic: versions

    script:
    // the human set is read for its ids and a sample to map, then deleted (host_reduce): keeping it costs a copy
    // of the input per method
    def db = "--db ${nohuman_index}${db_version ? " --db-version ${db_version}" : ""}"
    def host_files = is_paired(fastq) ? ["${name}_${unique_id}_human_1.fq.gz", "${name}_${unique_id}_human_2.fq.gz"]
                                      : ["${name}_${unique_id}_human.fq.gz"]
    """
    nohuman ${db} -t ${task.cpus} ${nohuman_output_args(name, unique_id, 'microbial', fastq)} ${fastq}
    nohuman --human ${db} -t ${task.cpus} ${nohuman_output_args(name, unique_id, 'human', fastq)} ${fastq}
    ${host_reduce("${unique_id}_${name}", host_files)}
    """

    stub:
    def suffixes = is_paired(fastq) ? ["_1", "_2"] : [""]
    def outs = suffixes.collect{ s -> "${name}_${unique_id}_microbial${s}.fq.gz" }
    // the database options a real run would use, for checking in stub runs
    def db = "--db ${nohuman_index}${db_version ? " --db-version ${db_version}" : ""}"
    """
    ${outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    ${host_reduce_stub("${unique_id}_${name}", fastq)}
    echo "${db}" > nohuman_db_args.txt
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
// --nohuman_r2_db_version (HPRC.r2, which holds every evaluation donor) as "nohuman_r2" with --nohuman_r2. Each index is
// --nohuman_index / --nohuman_r2_index if given (an existing nohuman database: a Kraken2 directory, or a --db root that
// nohuman downloaded into, where the wanted version is used if installed, else nohuman's newest), else downloaded once
// into the store directory.
// Emits [id, method, kept reads, host reads].
workflow nohuman {
    take:
        fastq_ch

    main:
        def wanted = []
        if (params.nohuman)
            wanted << [name: "nohuman", version: params.nohuman_db_version, path: params.nohuman_index]
        if (params.nohuman_r2)
            wanted << [name: "nohuman_r2", version: params.nohuman_r2_db_version, path: params.nohuman_r2_index]
        // a given --db root that holds the wanted version (a <version>/ directory) runs that version; any other path
        // (a Kraken2 directory) is used as it is
        given = channel.fromList(wanted.findAll{ w -> w.path }.collect{ w ->
            def index = file(resolve_path(w.path.toString()), checkIfExists: true)
            [w.name, index, index.resolve(w.version.toString()).isDirectory() ? w.version : ""] })
        def to_fetch = wanted.findAll{ w -> !w.path }
        download_nohuman_index(channel.fromList(to_fetch.collect{ w -> w.version }.unique()))
        fetched = channel.fromList(to_fetch.collect{ w -> [w.name, w.version] })
            .combine(download_nohuman_index.out)
            .filter{ _name, version, index_version, _index -> version == index_version }
            .map{ name, version, _index_version, index -> [name, index, version] }
        run_nohuman(fastq_ch.combine(given.mix(fetched)))

    emit:
        run_nohuman.out.classified
}
