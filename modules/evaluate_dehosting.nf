include { charon } from '../modules/charon'
include { deacon } from '../modules/deacon'
include { nohuman } from '../modules/nohuman'
include { evaluate_summary; mapping_index; read_qualities; resolve_path; collect_classifications; publish_reads;
          minimap2_microbial; map_host; extract_microbial_host_hits; kept_read_complexity; truth_not_kept;
          extract_truth_check_reads; truth_check_table } from '../modules/utils'
include { minimap2_microbial as minimap2_truth_check } from '../modules/utils'
include { extract_microbial_host_hits as extract_truth_check_queries } from '../modules/utils'
include { blast } from '../modules/blast'

// The methods enabled, by the name that labels them in all outputs
def enabled_methods() {
    return ["charon", "charon_host_only", "deacon", "deacon_sensitive", "nohuman"].findAll{ name -> params[name] }
}

// Runs every enabled method on every sample, then evaluates them all the same way. Each method gives
// [id, method, kept reads, host reads, report]; everything after that is one call per step for all methods, with
// results joined on [id, method].
workflow evaluate_dehosting {
    take:
    fastq_ch
    truth_ch    // [id, truth table] of the samples with one; may be empty

    main:
    mapping_index()
    refs = mapping_index.out.index
    ref_bed = file(resolve_path(params.ref_bed), type: "file", checkIfExists: true)
    // every read's length and quality, shared by all methods, for the leak rates on reads passing a quality filter
    read_qualities(fastq_ch)

    classified = channel.empty()
    unclassified = channel.empty()
    if (params.charon || params.charon_host_only) {
        charon(fastq_ch, refs)
        classified = classified.mix(charon.out.classified)
        unclassified = charon.out.unclassified
    }
    // deacon and nohuman write two FASTQ sets; their report is made from those
    two_sets = channel.empty()
    if (params.deacon || params.deacon_sensitive) {
        deacon(fastq_ch)
        two_sets = two_sets.mix(deacon.out)
    }
    if (params.nohuman) {
        nohuman(fastq_ch)
        two_sets = two_sets.mix(nohuman.out)
    }
    collect_classifications(two_sets)
    classified = classified.mix(collect_classifications.out)

    if (params.publish_reads) {
        publish_reads(classified.map{ id, method, kept, host, report -> [id, method, "microbial", kept] }
                        .mix(unclassified.map{ id, method, reads -> [id, method, "unclassified", reads] }))
    }

    reports = classified.map{ id, method, kept, host, report -> [id, method, report] }
    minimap2_microbial(classified.map{ id, method, kept, host, report -> [id, method, kept] }, refs)
    map_host(classified.map{ id, method, kept, host, report -> [id, method, host] }, refs)
    mapped = reports.join(map_host.out, by: [0, 1]).join(minimap2_microbial.out.sam, by: [0, 1])

    // BLAST runs once for all samples and methods; every [id, method] gets a result file, empty if it had no queries
    if (params.evaluate_microbial) {
        kept_reads = classified.map{ id, method, kept, host, report -> [id, method, kept] }
        extract_microbial_host_hits(minimap2_microbial.out.sam.join(kept_reads, by: [0, 1]), ref_bed)

        // Truth check (samples with a truth table): the reads with non-human truth that any method did not keep are
        // mapped (all of them) and BLASTed under the same scope as the kept reads, as the label truth_check
        truth_not_kept(reports.combine(truth_ch, by: 0))
        truth_ids = truth_not_kept.out.groupTuple()
        extract_truth_check_reads(truth_ids.join(fastq_ch))
        minimap2_truth_check(extract_truth_check_reads.out, refs)
        extract_truth_check_queries(minimap2_truth_check.out.sam.join(extract_truth_check_reads.out, by: [0, 1]), ref_bed)

        blast(extract_microbial_host_hits.out.mix(extract_truth_check_queries.out), read_qualities.out)
        blast.out.results
            .branch{ _id, label, _f ->
                truth: label == "truth_check"
                methods: true
            }
            .set{ blast_branched }
        blast_results = blast_branched.methods
        truth_check_table(truth_ids.join(truth_ch)
                            .join(minimap2_truth_check.out.sam.map{ id, _label, sam -> [id, sam] })
                            .join(blast_branched.truth.map{ id, _label, f -> [id, f] })
                            .join(read_qualities.out), ref_bed)
    } else {
        def no_blast = file("${projectDir}/resources/NO_BLAST", checkIfExists: true)
        blast_results = reports.map{ id, method, report -> [id, method, no_blast] }
    }

    // sequence complexity of the reads each method kept, or a placeholder
    if (params.kept_complexity) {
        kept_read_complexity(classified.map{ id, method, kept, host, report -> [id, method, kept] })
        complexity = kept_read_complexity.out
    } else {
        def no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)
        complexity = reports.map{ id, method, report -> [id, method, no_file] }
    }

    // [id, method, report, host_sam, host_sampled_ids, microbial_sam, blast_result, complexity, read_quals]
    evaluate_summary(mapped.join(blast_results, by: [0, 1]).join(complexity, by: [0, 1])
                        .combine(read_qualities.out, by: 0), ref_bed)

    emit:
    // [id, method] once a method has classified and mapped a sample. Slots are freed on this, not on the summary,
    // which waits for the pooled BLAST of all samples and so for every sample to pass the gate.
    done = mapped.map{ row -> [row[0], row[1]] }
}
