#!/usr/bin/env nextflow
include { samplesheetToList } from 'plugin/nf-schema'

// A path parameter: relative to the launch directory, else to the pipeline (resources/). A URL is downloaded once into
// <store_dir>/downloads.
def resolve_path(String path) {
    if (path.contains('://')) {
        def name = path.replaceAll(/\?.*$/, '').replaceAll(/\/content$/, '').tokenize('/').last()
        def dest = file("${params.store_dir}/downloads/${path.md5().take(8)}/${name}")
        if (!dest.exists()) {
            log.info "Downloading ${path} to ${dest}"
            def tmp = file("${dest}.part")
            tmp.parent.mkdirs()
            file(path).copyTo(tmp)
            tmp.moveTo(dest)
        }
        return dest
    }
    def local = file(path)
    return (path.startsWith('/') || local.exists()) ? local : file("${projectDir}/${path}")
}

// A samplesheet cell: an absent or empty value is null
def cell(value) {
    return (value == null || value == [] || value == '') ? null : value
}

// The --input samplesheet (checked against assets/schema_input.json), one map per sample:
// [id, fastq_1, fastq_2, bam, paired, shuffle, truth]. A sample is read pairs if it has fastq_2, or is a BAM/CRAM with paired
// true. All samples must be single-end or all paired: a run maps with one minimap2 preset, and pairs are Illumina.
// Read once per run (lib/Samplesheet.groovy keeps the rows).
def input_rows() {
    if (Samplesheet.rows != null)
        return Samplesheet.rows
    def rows = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json").collect{ row ->
        def (id, fastq_1, fastq_2, bam, paired, shuffle, truth) = row
        [id: id.toString(), fastq_1: cell(fastq_1), fastq_2: cell(fastq_2), bam: cell(bam),
         paired: cell(fastq_2) != null || (cell(bam) != null && paired == true), shuffle: shuffle == true,
         truth: cell(truth)]
    }
    if (rows.collect{ row -> row.paired }.unique().size() > 1)
        error "--input mixes single-end and paired samples: run them separately"
    // the Charon index (--read_type) would otherwise be the nanopore one while mapping and BLAST use short-read settings
    if (rows.any{ row -> row.paired } && params.read_type != "illumina")
        error "--input has read pairs, which are Illumina: give --read_type illumina"
    Samplesheet.rows = rows
    return rows
}

// Without a samplesheet (the --fasta_csv BLAST mode) there are no read pairs: --read_type decides the settings
def paired_input() {
    return params.input ? input_rows().any{ row -> row.paired } : false
}

def minimap2_preset() {
    return (paired_input() || params.read_type == "illumina") ? "sr" : "map-ont"
}

// Nanopore reads have a far higher error rate than Illumina: leaked human reads align at ~75% identity
// (Hall et al. artificial ONT), so the BLAST search and leak tier 3 use looser defaults for them.
def noisy_reads() {
    return minimap2_preset() == "map-ont"
}

// secondary alignments for the reads that are investigated (kept reads, truth-check reads): see minimap2_microbial
def minimap2_secondary() {
    return "--secondary=yes -N 5"
}

// Charon's low-complexity guard (v1.2.0+), for each uncalled read's reason (bin/read_scores.py): [compression,
// microbial-unique share]. --charon_guard_compression / --charon_guard_unique_prop if given, else the values in
// --charon_args (--low_complexity_compression / --low_complexity_unique_prop), else Charon's defaults: 0.25 and 0.3 for
// single-end reads, 0.3 and 0.3 for pairs. A compression threshold of 0 means no guard (Charon before v1.2.0).
// The value of an option in --charon_args (e.g. --low_complexity_compression 0.2), or null
def charon_arg(String name) {
    def tokens = params.charon_args.toString().replace('=', ' ').tokenize(' ')
    def i = tokens.indexOf(name)
    return (i >= 0 && i + 1 < tokens.size()) ? tokens[i + 1] as double : null
}

def charon_guard() {
    def c = params.charon_guard_compression != null ? params.charon_guard_compression as double : charon_arg('--low_complexity_compression')
    def u = params.charon_guard_unique_prop != null ? params.charon_guard_unique_prop as double : charon_arg('--low_complexity_unique_prop')
    def defaults = paired_input() ? [0.3, 0.3] : [0.25, 0.3]
    return [c != null ? c : defaults[0], u != null ? u : defaults[1]]
}

def charon_guard_args() {
    def (c, u) = charon_guard()
    return "--guard_compression ${c} --guard_unique_prop ${u} --confidence_edges ${params.uncalled_confidence_edges}"
}

def blast_min_pident() {
    return params.blast_min_pident != null ? params.blast_min_pident : (noisy_reads() ? 70 : 90)
}

def blast_min_cov() {
    return params.blast_min_cov != null ? params.blast_min_cov : (noisy_reads() ? 50 : 80)
}

// dc-megablast seeds on discontiguous words, so it finds hits megablast misses in error-rich reads. It is used for
// the human search (--blast_human_db) only: against core_nt it is far too slow (over 20 h for ~5,000 nanopore reads).
def blast_task() {
    return params.blast_task ?: (noisy_reads() ? "dc-megablast" : "megablast")
}

// -task for the core_nt (or nt) searches: megablast unless --blast_task is given
def blast_db_task() {
    return params.blast_task ?: "megablast"
}

// identity filter applied during the search: no stricter than tier 3 needs
def blast_search_pident() {
    return Math.min(85, blast_min_pident() as double)
}

// Reads travel as one file, or a list of two (R1, R2) for a pair
def is_paired(reads) {
    return reads instanceof List
}

def reads_prefix(unique_id, reads) {
    return is_paired(reads) ? "${unique_id}" : reads.baseName
}

def first_file(reads) {
    return is_paired(reads) ? reads[0] : reads
}

def reads_glob(prefix, category, reads) {
    return is_paired(reads) ? "${prefix}_${category}_?.f*q.gz" : "${prefix}_${category}.f*q.gz"
}

def reads_name(reads) {
    return is_paired(reads) ? reads[0].baseName : reads.baseName
}

// The command a process runs to report its tool's version (the versions topic). A stub run (-stub) reports "stub",
// so it does not need the tool, which is only in the process's container.
def tool_version(String command) {
    return workflow.stubRun ? "echo stub" : command
}

process bam_to_fastq {
    label "process_medium"
    tag "${unique_id}"
    container "community.wave.seqera.io/library/samtools:1.21--1929a413d00e1d7a"

    input:
    tuple val(unique_id), path(bam), val(paired)
    path(cram_ref)

    output:
    tuple val(unique_id), path(paired ? "${unique_id}_R*.fastq.gz" : "${bam.baseName}.fastq.gz"), emit: fastq
    tuple val("${task.process}"), val('samtools'), eval(tool_version('samtools --version | head -1 | cut -d" " -f2')), topic: versions

    script:
    def ref = cram_ref.name == "NO_FILE" ? "" : "--reference ${cram_ref}"
    if (paired) {
        """
        # primary alignments only, grouped by read name so that mates are adjacent
        samtools view -u ${ref} -F 0x900 ${bam} \
          | samtools collate -O -u - collate_tmp \
          | samtools fastq -n -1 "${unique_id}_R1.fastq.gz" -2 "${unique_id}_R2.fastq.gz" -0 /dev/null -s /dev/null -
        """
    } else {
        """
        # a file holding pairs needs paired true: as single-end, both mates would become reads with the same id.
        # Only the first records are looked at (reading on stops at head, so samtools' exit status is ignored).
        n_paired=\$( (samtools view ${ref} ${bam} || true) | head -1000 | awk '\$2 % 2 == 1' | wc -l)
        if [ "\$n_paired" -gt 0 ]; then
          echo "${bam} holds read pairs: set paired true in its samplesheet row" >&2
          exit 1
        fi
        # host evaluation and charon's model use the first reads, which in a sorted file all come from chr1
        sorted=\$(samtools view -H ${ref} ${bam} | grep -c "SO:coordinate" || true)
        if [ "\$sorted" -gt 0 ]; then
          samtools collate -O -u -@ ${task.cpus} ${ref} ${bam} collate_tmp | samtools fastq -
        else
          samtools fastq ${ref} ${bam}
        fi | bgzip -@ ${task.cpus} > "${bam.baseName}.fastq.gz"
        """
    }

    stub:
    def outs = paired ? ["${unique_id}_R1.fastq.gz", "${unique_id}_R2.fastq.gz"] : ["${bam.baseName}.fastq.gz"]
    """
    ${outs.collect{ out -> "printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip > ${out}" }.join("\n    ")}
    """
}

process stage_fastq {
    // downloads a remote input once, rather than once per classifier
    label "process_single"
    tag "${unique_id}"

    input:
    tuple val(unique_id), path(fastq)

    output:
    tuple val(unique_id), path("staged_*")

    script:
    """
    for f in ${fastq}; do mv "\$f" "staged_\$f"; done
    """

    stub:
    """
    for f in ${fastq}; do cp -L "\$f" "staged_\$f"; done
    """
}

process shuffle_fastq {
    // Charon fits its model on the first reads, so a file grouped by source genome (as the Hall et al. mixtures
    // are) is shuffled first. In memory (seqkit's two-pass mode is FASTA only); the same seed shuffles both files
    // of a pair the same way, so mates stay in step. seqkit is pinned, as another version may give another order.
    label "process_medium_plus_mem"
    label "error_retry"
    container "quay.io/biocontainers/seqkit:2.14.0--hb192632_0"
    tag "${unique_id}"

    input:
    tuple val(unique_id), path(fastq)

    output:
    tuple val(unique_id), path("shuffled_*")

    script:
    def files = fastq instanceof List ? fastq : [fastq]
    def cmds = files.collect{ f ->
        "seqkit shuffle -s ${params.shuffle_seed} -j ${task.cpus} \"${f}\" -o \"shuffled_${f.name.replaceFirst(/^staged_/, '')}\""
    }.join("\n")
    """
    ${cmds}
    """

    stub:
    def copies = (fastq instanceof List ? fastq : [fastq]).collect{ f ->
        "cp -L \"${f}\" \"shuffled_${f.name.replaceFirst(/^staged_/, '')}\""
    }.join("\n    ")
    """
    ${copies}
    """
}

// Built once into the store dir. The reference size is in the name, so a changed reference is indexed again.
process minimap2_index {
    label "process_medium"
    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"
    storeDir "${params.store_dir}/minimap2/"
    maxForks 1

    input:
        path refs
        val index_name
    output:
        path(index_name)

    script:
        """
        minimap2 -x ${minimap2_preset()} -t ${task.cpus} -d "${index_name}" ${refs}
        """

    stub:
        """
        touch "${index_name}"
        """
}

workflow mapping_index {
    main:
    if ( params.evaluate_host || params.evaluate_microbial ) {
        refs = file(resolve_path(params.refs), type: "file", checkIfExists: true)
        index_name = "${refs.simpleName}.${refs.size()}.${minimap2_preset()}.mmi"
        log.info "minimap2 index: ${file(params.store_dir).toAbsolutePath()}/minimap2/${index_name} (built if missing)"
        minimap2_index(refs, index_name)
        index_ch = minimap2_index.out
    } else {
        index_ch = channel.value(file("${projectDir}/assets/NO_FILE", checkIfExists: true))
    }

    emit:
    index = index_ch
}

// Map the reads a method keeps (calls microbial) to the reference. A method that keeps no reads gets a SAM with only a
// header, which every later step reads as no alignments. Without --evaluate_microbial, an empty placeholder.
// Up to 5 secondary alignments are written (flag 256), so a read's best non-human alignment is seen beside a human
// primary (map_state both) and the other way round; the primary, its MAPQ and the leak tiers do not change, as
// evaluate.py reads only primary and supplementary records for them.
process minimap2_microbial {

    label "process_medium"
    tag "${unique_id} ${method}"
    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"

    input:
        tuple val(unique_id), val(method), path(fastq)
        path refs
    output:
        tuple val(unique_id), val(method), path("${unique_id}.${method}.microbial.sam"), emit: sam
        tuple val("${task.process}"), val('minimap2'), eval(tool_version('minimap2 --version')), topic: versions
    script:
        if ( params.evaluate_microbial ) {
            """
            minimap2 -ax ${minimap2_preset()} ${refs} ${fastq} ${minimap2_secondary()} -t ${task.cpus} --sam-hit-only > "${unique_id}.${method}.microbial.sam"
            """
        } else {
            """
            touch "${unique_id}.${method}.microbial.sam"
            """
        }

    stub:
        """
        printf '@HD\\tVN:1.6\\n' > "${unique_id}.${method}.microbial.sam"
        """
}

// Sequence complexity (gzip compression ratio, as Charon's) and GC fraction of every read a method kept (--kept_complexity)
process kept_read_complexity {

    label "process_single"
    tag "${unique_id} ${method}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), val(method), path(kept_reads)

    output:
    tuple val(unique_id), val(method), path("${unique_id}.${method}.complexity.tsv.gz")

    script:
    """
    read_complexity.py -o ${unique_id}.${method}.complexity.tsv.gz ${is_paired(kept_reads) ? "${kept_reads[0]} ${kept_reads[1]}" : kept_reads}
    """

    stub:
    """
    printf 'read_id\\tcompression\\tgc\\n' | gzip > ${unique_id}.${method}.complexity.tsv.gz
    """
}

// One line per read, or per pair (from R1), for a method whose output is two FASTQ sets (deacon, nohuman). The host
// reads come as the id list its task derived (host_reduce), not as the reads themselves
process collect_classifications {

    label "process_low"
    tag "${unique_id} ${method}"
    container "community.wave.seqera.io/library/samtools:1.21--1929a413d00e1d7a"

    input:
    tuple val(unique_id), val(method), path(microbial_fastq), path(host_ids), path(host_sample)

    output:
    tuple val(unique_id), val(method), path(microbial_fastq), path(host_sample), path("${unique_id}.${method}.out")

    script:
    """
    echo -e "read_id\tclassification" > "${unique_id}.${method}.out"
    zcat -f ${first_file(microbial_fastq)} | awk 'NR%4==1 {id=substr(\$1,2); sub(/\\/[12]\$/, "", id); print id "\tmicrobial"}' >> "${unique_id}.${method}.out"
    awk '{print \$1 "\thuman"}' ${host_ids} >> "${unique_id}.${method}.out"
    """

    stub:
    """
    printf 'read_id\\tclassification\\n' > "${unique_id}.${method}.out"
    """
}

// The reads a method calls host are needed only as a list of read ids (for the classification report) and, with
// --evaluate_host, as a random sample of --host_eval_reads reads to map. Keeping the whole set is about one
// copy of the input per method per sample in the work directory, held until the run ends (a 30-sample nanopore run
// came to 14 TB and filled the disk), so every method derives both inside its own task and deletes the reads.
// The sample is drawn exactly as the former sample_host_reads process drew it (seqkit sample, two-pass, by number,
// --shuffle_seed), so a seed gives the same reads as before, as long as the container's seqkit is the same version
// (2.14.0): a method's container needs seqkit only with --evaluate_host. Both files of a pair are sampled with the
// same seed, so the same pairs are kept; by number gives about, not exactly, that many reads. The first reads of a
// file would be biased when it is ordered (e.g. by source genome, or a sorted BAM), which is why they are sampled
// rather than taken from the head. host_files are the files the task has just
// written (R1 first); out_prefix names what is kept: <prefix>_host_ids.txt and <prefix>_host_sample[_1,_2].fq.
def host_reduce(out_prefix, List host_files, boolean want_ids = true) {
    def r1 = host_files[0]
    def outs = host_files.size() > 1 ? ["${out_prefix}_host_sample_1.fq", "${out_prefix}_host_sample_2.fq"]
                                     : ["${out_prefix}_host_sample.fq"]
    def lines = []
    if (want_ids)
        lines << """gzip -cdf ${r1} | awk 'NR % 4 == 1 { id = substr(\$1, 2); sub(/\\/[12]\$/, "", id); print id }' > ${out_prefix}_host_ids.txt"""
    if (params.evaluate_host) {
        lines << """command -v seqkit > /dev/null || { echo "--evaluate_host samples the host reads with seqkit (2.14.0), which this container lacks" >&2; exit 1; }"""
        [host_files, outs].transpose().each{ f, out ->
            lines << "seqkit sample -2 -s ${params.shuffle_seed} -n ${params.host_eval_reads} ${f} -o ${out}"
        }
    } else {
        // without --evaluate_host minimap2_host writes placeholders and never reads these
        outs.each{ out -> lines << ": > ${out}" }
    }
    lines << "rm -f ${host_files.join(' ')}"
    return lines.join("\n    ")
}

// What host_reduce leaves behind, for a process's output declaration
def host_reduce_glob(out_prefix, reads) {
    return is_paired(reads) ? "${out_prefix}_host_sample_?.fq" : "${out_prefix}_host_sample.fq"
}

// Placeholder host files for a stub run, in place of what host_reduce would leave
def host_reduce_stub(out_prefix, reads, boolean want_ids = true) {
    def outs = is_paired(reads) ? ["${out_prefix}_host_sample_1.fq", "${out_prefix}_host_sample_2.fq"]
                                : ["${out_prefix}_host_sample.fq"]
    def lines = outs.collect{ out -> "printf '@r1\\nACGT\\n+\\nIIII\\n' > ${out}" }
    if (want_ids)
        lines << "printf 'r1\\n' > ${out_prefix}_host_ids.txt"
    return lines.join("\n    ")
}

process minimap2_host {

    label "process_medium"
    tag "${unique_id} ${method}"

    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"


    input:
        tuple val(unique_id), val(method), path(fastq)
        path refs
    output:
        tuple val(unique_id), val(method), path("${unique_id}.${method}.host.sam"), path("${unique_id}.${method}.host_sampled.txt")
    script:
        if ( params.evaluate_host == true ) {
            preset = minimap2_preset()
            """
            # the sampled reads, so that reads not sampled are not counted as unmapped
            awk 'NR%4==1 {print substr(\$1,2)}' ${first_file(fastq)} | sed 's#/[12]\$##' > "${unique_id}.${method}.host_sampled.txt"
            minimap2 -ax ${preset} ${refs} ${fastq} --secondary=no -N 1 -t ${task.cpus} --sam-hit-only > "${unique_id}.${method}.host.sam"
            """
        } else {
            """
            touch "${unique_id}.${method}.host.sam" "${unique_id}.${method}.host_sampled.txt"
            """
        }

    stub:
        """
        printf '@HD\\tVN:1.6\\n' > "${unique_id}.${method}.host.sam"
        touch "${unique_id}.${method}.host_sampled.txt"
        """
}

// Map the sample of the reads a method calls host that the method's own task drew (host_reduce), or, without
// --evaluate_host, write empty placeholders from the empty ones it left
workflow map_host {
    take:
        fastq_ch        // [id, method, the host sample host_reduce kept]
        refs
    main:
        minimap2_host(fastq_ch, refs)
    emit:
        minimap2_host.out
}

// Shell commands appending reads of a FASTQ (or both files of a pair, as /1 and /2) to a FASTA: those whose id is
// (keep "(id in ids)") or is not (keep "!(id in ids)") in the file of names `list`, or every read (list null, keep "1")
def fasta_of_reads(reads, out, list, keep) {
    def files = is_paired(reads) ? reads : [reads]
    return files.withIndex().collect{ f, i ->
        def suffix = files.size() > 1 ? "/${i + 1}" : ""
        def ids = list ? "NR==FNR {ids[\$1]; next} " : ""
        "zcat -f ${f} | awk -v suffix='${suffix}' '${ids}FNR%4==1 {id=substr(\$1, 2); sub(/\\/[12]\$/, \"\", id); keep=${keep}; if (keep) print \">\" id suffix} FNR%4==2 && keep' ${list ?: ''} - >> ${out}"
    }.join("\n    ")
}

process extract_microbial_host_hits {

    label "process_single"
    tag "${unique_id} ${method}"
    container "community.wave.seqera.io/library/samtools:1.21--1929a413d00e1d7a"

    input:
    tuple val(unique_id), val(method), path(sam_file), path(kept_reads)
    path ref_bed

    output:
    // unique names, as the files of all samples and methods are staged together for BLAST
    tuple val(unique_id), val(method), path("${unique_id}.${method}.query.fasta")

    script:
    // The reads with an alignment in the human regions, taken from the kept FASTQ rather than the SAM: for a pair the
    // other mate may be unmapped (and so not in the SAM, --sam-hit-only) or map elsewhere, and it can carry the human
    // evidence. Both mates are written, as /1 and /2; evaluate.py takes the more human one.
    // With --blast_unmapped, also the reads which map nowhere in the reference (not in the SAM at all, so neither human
    // nor EBV/fungi/Mycoplasma), for leak tier 1a.
    def out = "${unique_id}.${method}.query.fasta"
    def unmapped = params.blast_unmapped ? """
    samtools view ${sam_file} | cut -f1 | sed 's#/[12]\$##' | sort -u > mapped.txt
    if [ -s mapped.txt ]; then
    ${fasta_of_reads(kept_reads, out, "mapped.txt", "!(id in ids)")}
    else
    ${fasta_of_reads(kept_reads, out, null, "1")}
    fi""" : ""
    """
    samtools view -L ${ref_bed} ${sam_file} | cut -f1 | sed 's#/[12]\$##' | sort -u > names.txt
    : > ${out}
    # with no names, awk's NR==FNR would read the whole FASTQ into memory as names: there is nothing to extract
    if [ -s names.txt ]; then
    ${fasta_of_reads(kept_reads, out, "names.txt", "(id in ids)")}
    fi
    ${unmapped}
    """

    stub:
    """
    touch "${unique_id}.${method}.query.fasta"
    """
}

// Maps all the reads charon leaves unclassified, not a sample
process minimap2_unclassified {

    label "process_medium"
    label "error_ignore"
    tag "${unique_id} ${method}"
    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"

    input:
        tuple val(unique_id), val(method), path(fastq)
        path refs
    output:
        tuple val(unique_id), val(method), path("${unique_id}.${method}.unclassified.sam")
    script:
        """
        minimap2 -ax ${minimap2_preset()} ${refs} ${fastq} --secondary=no -N 1 -t ${task.cpus} --sam-hit-only > "${unique_id}.${method}.unclassified.sam"
        """

    stub:
        """
        printf '@HD\\tVN:1.6\\n' > "${unique_id}.${method}.unclassified.sam"
        """
}

process alignment_table {

    label "process_low"
    label "error_ignore"
    tag "${unique_id} ${method}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
        tuple val(unique_id), val(method), path(sam)
        path ref_bed
    output:
        path "${unique_id}_${method}_unclassified_alignments.csv.gz"
    script:
        """
        alignment_table.py --sam ${sam} --ref_bed ${ref_bed} --out "${unique_id}_${method}_unclassified_alignments.csv.gz"
        """

    stub:
        """
        printf 'read_id\\n' | gzip > "${unique_id}_${method}_unclassified_alignments.csv.gz"
        """
}

process publish_reads {

    label "process_single"
    label "error_ignore"
    tag "${unique_id} ${method}"

    input:
    tuple val(unique_id), val(method), val(category), path(reads, stageAs: "in/*")

    output:
    path "${unique_id}_${method}_${category}*.f*q.gz"

    script:
    def files = reads instanceof List ? reads : [reads]
    def copies = files.withIndex().collect{ f, i ->
        def suffix = files.size() > 1 ? "_${i + 1}" : ""
        def out = "${unique_id}_${method}_${category}${suffix}.fastq.gz"
        "cp -L \"${f}\" tmp.gz && (gzip -t tmp.gz 2>/dev/null && mv tmp.gz ${out} || gzip -c \"${f}\" > ${out})"
    }
    """
    ${copies.join("\n    ")}
    """

    stub:
    def outs = (reads instanceof List ? reads : [reads]).withIndex().collect{ f, i ->
        "${unique_id}_${method}_${category}${reads instanceof List && reads.size() > 1 ? '_' + (i + 1) : ''}.fastq.gz"
    }
    """
    ${outs.collect{ out -> "printf '' | gzip > ${out}" }.join("\n    ")}
    """
}


// Length and mean quality of every read, for leak rates on the reads passing --min_eval_qual and --min_eval_length
process read_qualities {

    label "process_single"
    tag "${unique_id}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), path(reads)

    output:
    tuple val(unique_id), path("${unique_id}.read_quals.tsv.gz")

    script:
    """
    read_qualities.py -o ${unique_id}.read_quals.tsv.gz ${is_paired(reads) ? "${reads[0]} ${reads[1]}" : reads}
    """

    stub:
    """
    printf 'read_id\tlength\tmean_q\n' | gzip > ${unique_id}.read_quals.tsv.gz
    """
}

process evaluate_summary {

    label "process_low"
    tag "${unique_id} ${classifier}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), val(classifier), path(report), path(host_sam), path(host_sampled_ids), path(microbial_sam), path(blast_result), path(complexity), path(read_quals)
    path(ref_bed)
    // annotation classes of T2T (annotation_class.py prepare), or NO_FILE
    path(annotation_classes)

    output:
    tuple val(unique_id), val(classifier), emit: done
    path "${unique_id}*_summary.csv", emit: summary
    path "${unique_id}*_full.csv", emit: full
    path "${unique_id}*_calls.*", emit: calls
    path "${unique_id}*_leaks.*", emit: leaks
    path "${unique_id}*_data.csv", emit: data
    path "${unique_id}*_strata.csv", emit: strata
    path "${unique_id}*_accs.csv", emit: accs, optional:true
    // Charon's scores for every read (charon methods only)
    path "${unique_id}*_scores.*", emit: scores, optional:true

    script:
    """
    evaluate.py \
      -i ${report} \
      --microbial_sam ${microbial_sam} \
      --host_sam ${host_sam} \
      --host_sampled_ids ${host_sampled_ids} \
      ${params.evaluate_host ? "" : "--no_host_mapping"} \
      ${params.evaluate_microbial ? "" : "--no_microbial_mapping"} \
      ${params.blast_nonhuman ? "--blast_nonhuman" : ""} \
      ${params.blast_unmapped && params.evaluate_microbial ? "--blast_unmapped" : ""} \
      ${complexity.name == "NO_FILE" ? "" : "--complexity ${complexity}"} \
      --blast_result ${blast_result} \
      --classifier ${classifier} \
      --sample_id ${unique_id} \
      --ref_bed ${ref_bed} \
      --min_blast_cov ${blast_min_cov()} \
      --min_blast_pident ${blast_min_pident()} \
      --min_aligned_prop ${params.leak_min_aligned_prop} \
      --min_mapq ${params.leak_min_mapq} \
      --bitscore_ratio ${params.blast_bitscore_ratio} \
      --read_quals ${read_quals} \
      --min_eval_qual ${params.min_eval_qual} \
      --min_eval_length ${params.min_eval_length} \
      ${annotation_classes.name == "NO_FILE" ? "" : "--annotation_classes ${annotation_classes}"} \
      ${classifier.startsWith("charon") ? charon_guard_args() : ""} ${paired_input() ? "--paired" : ""} \
      -p "${unique_id}_${classifier}"
    """

    stub:
    def prefix = "${unique_id}_${classifier}"
    """
    printf 'sample_id\\n${unique_id}\\n' > ${prefix}_summary.csv
    printf 'read_id\\n' > ${prefix}_full.csv
    printf 'read_id\\n' | gzip > ${prefix}_calls.csv.gz
    printf 'read_id\\n' | gzip > ${prefix}_leaks.csv.gz
    printf 'read_id\\n' > ${prefix}_microbial_data.csv
    printf 'sample_id,classifier,stratum,n_reads,n_sampled,n_searched,n_failed\\n' > ${prefix}_strata.csv
    ${classifier.startsWith("charon") ? "printf 'read_id\\n' | gzip > ${prefix}_scores.csv.gz" : ""}
    """
}
// ---- Truth check: the reads with non-human truth that a method did not keep (samples with a truth table) ----

// The reads of one method's report with non-human truth that the method did not keep
process truth_not_kept {

    label "process_single"
    tag "${unique_id} ${method}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), val(method), path(report), path(truth)

    output:
    tuple val(unique_id), path("${unique_id}.${method}.truth_ids.txt")

    script:
    """
    truth_check.py ids --report ${report} --classifier ${method} --truth ${truth} --human_labels ${truth_human_labels()} \
      --out ${unique_id}.${method}.truth_ids.txt
    """

    stub:
    """
    touch ${unique_id}.${method}.truth_ids.txt
    """
}

def truth_human_labels() {
    return params.truth_human_labels.toString().tokenize(',').collect{ label -> "'${label.trim()}'" }.join(' ')
}

// The reads of a sample listed in any of its methods' truth_ids files, as FASTQ (both files of a pair)
process extract_truth_check_reads {

    label "process_single"
    tag "${unique_id}"
    container "community.wave.seqera.io/library/samtools:1.21--1929a413d00e1d7a"

    input:
    tuple val(unique_id), path(ids, stageAs: "ids/*"), path(reads)

    output:
    tuple val(unique_id), val("truth_check"), path("${unique_id}.truth_check*.fastq")

    script:
    def files = is_paired(reads) ? reads : [reads]
    def outs = is_paired(reads) ? ["${unique_id}.truth_check_1.fastq", "${unique_id}.truth_check_2.fastq"] : ["${unique_id}.truth_check.fastq"]
    def cmds = [files, outs].transpose().collect{ f, out ->
        "zcat -f ${f} | awk 'NR==FNR {ids[\$1]; next} FNR%4==1 {id=substr(\$1, 2); sub(/\\/[12]\$/, \"\", id); keep=(id in ids)} keep' names.txt - > ${out}"
    }.join("\n    ")
    // with no names, awk's NR==FNR would read the whole FASTQ into memory as names: there is nothing to extract
    """
    cat ids/* | cut -f1 | sort -u > names.txt
    touch ${outs.join(' ')}
    if [ -s names.txt ]; then
    ${cmds}
    fi
    """

    stub:
    def outs = is_paired(reads) ? ["${unique_id}.truth_check_1.fastq", "${unique_id}.truth_check_2.fastq"] : ["${unique_id}.truth_check.fastq"]
    """
    touch ${outs.join(' ')}
    """
}

// The per-read table of the truth-check reads of a sample: truth, the methods that did not keep them, mapping and BLAST
process truth_check_table {

    label "process_low"
    tag "${unique_id}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), path(ids, stageAs: "ids/*"), path(truth), path(sam), path(blast_result), path(read_quals)
    path(ref_bed)
    path(annotation_classes)

    output:
    path "${unique_id}_truth_check.*"
    path "${unique_id}_truth_check_strata.csv"

    script:
    """
    truth_check.py table --sample ${unique_id} --ids ids/* --truth ${truth} --human_labels ${truth_human_labels()} \
      --sam ${sam} --blast_result ${blast_result} --read_quals ${read_quals} --ref_bed ${ref_bed} \
      ${params.blast_nonhuman ? "--blast_nonhuman" : ""} ${params.blast_unmapped ? "--blast_unmapped" : ""} \
      --min_blast_cov ${blast_min_cov()} --min_blast_pident ${blast_min_pident()} --bitscore_ratio ${params.blast_bitscore_ratio} \
      --min_aligned_prop ${params.leak_min_aligned_prop} --min_mapq ${params.leak_min_mapq} \
      --min_eval_qual ${params.min_eval_qual} --min_eval_length ${params.min_eval_length} --prefix ${unique_id}_truth_check \
      ${annotation_classes.name == "NO_FILE" ? "" : "--annotation_classes ${annotation_classes}"}
    """

    stub:
    """
    printf 'read_id\\n' | gzip > ${unique_id}_truth_check.csv.gz
    printf 'sample_id,classifier,stratum,n_reads,n_sampled,n_searched,n_failed\\n' > ${unique_id}_truth_check_strata.csv
    """
}
