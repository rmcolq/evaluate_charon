#!/usr/bin/env nextflow
include { resolve_path; is_paired; reads_prefix; reads_glob; host_reduce; host_reduce_glob; host_reduce_stub;
          tool_version; minimap2_unclassified; alignment_table } from '../modules/utils'

// Charon fits its chunks and its model-fitting read cache to --max-memory, so that limit sets its results as well as
// its memory. It stays at 80% of 1.5 times the index plus 12 GB (17 GB with the 7.1 GB nanopore index, 11 GB with the
// 1.3 GB host-only one) and does not change with the attempt, so a retry gives the same calls.
def charon_budget(db) {
    return new nextflow.util.MemoryUnit((db.size() * 1.5) as long + 12.GB.toBytes())
}

// What a task reserves, which only decides how many run side by side. Charon stays well under its budget: it peaked at
// 9.6 GB (nanopore index) and 3.6 GB (host-only) on 10 HPRC ONT samples of 0.3 to 1.7 M reads, the same for every
// sample size, and at 14.3 GB and 5.3 GB with an older version. 1.5 times the index plus 4 GB (14.7 GB and 6 GB) covers
// those; a task that runs out is retried with twice as much.
def charon_memory(db, attempt) {
    return new nextflow.util.MemoryUnit((db.size() * 1.5) as long + 4.GB.toBytes()) * attempt
}

// A prebuilt Charon index from Zenodo, fetched once (already decompressed and md5-checked) into
// <store_dir>/charon_indexes/<record or "latest">/charon_<size>[_host_only].<tech>.idx
process fetch_charon_index {

    label "process_single"
    label "error_retry"
    container params.charon_container
    storeDir { "${params.store_dir}/charon_indexes/${params.charon_index_record ?: 'latest'}" }

    input:
    tuple val(name), val(tech), val(size), val(host_only), val(kept_category)

    output:
    tuple val(name), path("charon_${size}${host_only ? '_host_only' : ''}.${tech}.idx"), val(kept_category)

    script:
    def record = params.charon_index_record ? "--record ${params.charon_index_record}" : ""
    """
    charon fetch --tech ${tech} --size ${size} ${host_only ? '--host-only' : ''} ${record} -o .
    """

    stub:
    """
    echo "${tech} ${size} ${host_only} ${params.charon_index_record}" > charon_${size}${host_only ? '_host_only' : ''}.${tech}.idx
    """
}

// kept_category is the category of reads kept: "microbial", or "non_host" for a host-only index
process run_charon {

    // no resource label: a label's memory in conf/base.config would override this one (config beats the process)
    label "process_long"
    cpus { 6 * task.attempt }
    memory { charon_memory(db, task.attempt) }
    tag "${unique_id} ${name}"
    container params.charon_container


    input:
    tuple val(unique_id), path(fastq), val(name), path(db), val(kept_category)

    output:
    tuple val(unique_id), val(name),
          path("${reads_glob(reads_prefix(unique_id, fastq), kept_category, fastq)}"),
          path("${host_reduce_glob(reads_prefix(unique_id, fastq), fastq)}"),
          path("${unique_id}_${name}.out"), emit: classified
    tuple val("${task.process}"), val('charon'), eval(tool_version('charon --version | sed "s/Charon version: //"')), topic: versions

    script:
    // charon writes its own report, so only the sample of the host reads is kept (host_reduce); the glob covers
    // both .fq.gz and .fastq.gz, as reads_glob does
    def prefix = reads_prefix(unique_id, fastq)
    def host_files = is_paired(fastq) ? ["${prefix}_human_1.f*q.gz", "${prefix}_human_2.f*q.gz"]
                                      : ["${prefix}_human.f*q.gz"]
    """
    charon dehost ${fastq} \
      --db ${db} \
      ${params.charon_args} \
      --log charon_${unique_id}.log \
      --extract all \
      --prefix ${reads_prefix(unique_id, fastq)} \
      -t ${task.cpus} \
      --max-memory ${(charon_budget(db).toGiga() * 0.8) as int} \
      > ${unique_id}_${name}.out
    ${host_reduce(prefix, host_files, false)}
    """

    stub:
    def prefix = reads_prefix(unique_id, fastq)
    def suffixes = is_paired(fastq) ? ["_1", "_2"] : [""]
    def outs = suffixes.collect{ s -> "${prefix}_${kept_category}${s}.fq.gz" }
    """
    ${outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    ${host_reduce_stub(prefix, fastq, false)}
    touch ${unique_id}_${name}.out
    """
}

// charon does not extract unclassified reads (status U in its report), so take them from the input by name
process extract_unclassified_reads {

    label "process_low"
    label "error_ignore"
    tag "${unique_id} ${name}"
    container "community.wave.seqera.io/library/samtools:1.21--1929a413d00e1d7a"

    input:
    tuple val(unique_id), path(fastq), val(name), path(report)

    output:
    tuple val(unique_id), val(name), path("${unique_id}_${name}_unclassified*.fastq.gz")

    script:
    def files = fastq instanceof List ? fastq : [fastq]
    def outs = files.withIndex().collect{ f, i -> "${unique_id}_${name}_unclassified${files.size() > 1 ? '_' + (i + 1) : ''}.fastq.gz" }
    def extract = [files, outs].transpose().collect{ f, out ->
        "zcat -f ${f} | awk 'NR==FNR {ids[\$1]; next} FNR%4==1 {id=substr(\$1, 2); sub(/\\/[12]\$/, \"\", id); keep=(id in ids)} keep' ids.txt - | gzip > ${out}"
    }
    """
    awk -F'\t' '\$1 == "U" {print \$2}' ${report} | sed 's#/[12]\$##' > ids.txt
    # with no ids, awk's NR==FNR would read the whole FASTQ into memory as ids: write empty files instead
    if [ -s ids.txt ]; then
    ${extract.join("\n    ")}
    else
    ${outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    fi
    """

    stub:
    def stub_outs = (fastq instanceof List ? fastq : [fastq]).withIndex().collect{ f, i ->
        "${unique_id}_${name}_unclassified${fastq instanceof List && fastq.size() > 1 ? '_' + (i + 1) : ''}.fastq.gz" }
    """
    ${stub_outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    """
}

// Charon with each index asked for: the full index (--charon) and the host-only one (--charon_host_only), each --db /
// --db_host_only if given, else the prebuilt index for --read_type from Zenodo (host-only indexes are only built big).
// Emits [id, method, kept reads, host reads, report] per sample and index, and the reads it leaves unclassified.
workflow charon {
    take:
        fastq_ch
        refs

    main:
        def tech = params.read_type == "illumina" ? "illumina" : "nanopore"
        def wanted = []
        if (params.charon)
            wanted << [name: "charon", db: params.db, size: params.charon_index, host_only: false, kept: "microbial"]
        if (params.charon_host_only)
            wanted << [name: "charon_host_only", db: params.db_host_only, size: "big", host_only: true, kept: "non_host"]

        given = channel.fromList(wanted.findAll{ w -> w.db }.collect{ w ->
            [w.name, file(resolve_path(w.db), type: "file", checkIfExists: true), w.kept] })
        fetch_charon_index(channel.fromList(wanted.findAll{ w -> !w.db }.collect{ w ->
            [w.name, tech, w.size, w.host_only, w.kept] }))
        indexes = given.mix(fetch_charon_index.out)

        run_charon(fastq_ch.combine(indexes))

        // the uncalled reads are needed to publish them and to investigate them (--evaluate_microbial: mapped, and a
        // stratified sample BLASTed, in modules/evaluate_dehosting.nf)
        if ( params.publish_reads || params.evaluate_microbial ) {
            extract_unclassified_reads(fastq_ch.combine(
                run_charon.out.classified.map{ id, name, kept, host, report -> [id, name, report] }, by: 0))
            unclassified = extract_unclassified_reads.out
            if ( params.publish_reads && params.map_unclassified ) {
                minimap2_unclassified(unclassified, refs)
                alignment_table(minimap2_unclassified.out, file(resolve_path(params.ref_bed), type: "file", checkIfExists: true))
            }
        } else {
            unclassified = channel.empty()
        }

    emit:
        classified = run_charon.out.classified
        unclassified
}
