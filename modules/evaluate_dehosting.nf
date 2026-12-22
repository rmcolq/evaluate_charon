include { charon } from '../modules/charon'
include { deacon } from '../modules/deacon'
include { nohuman } from '../modules/nohuman'
include { evaluate_summary; mapping_index; read_qualities; resolve_path; minimap2_preset; collect_classifications; publish_reads;
          minimap2_microbial; map_host; extract_microbial_host_hits; kept_read_complexity; truth_not_kept;
          extract_truth_check_reads; truth_check_table } from '../modules/utils'
include { minimap2_microbial as minimap2_truth_check } from '../modules/utils'
include { extract_microbial_host_hits as extract_truth_check_queries } from '../modules/utils'
include { minimap2_microbial as minimap2_uncalled } from '../modules/utils'
include { extract_microbial_host_hits as extract_uncalled_queries } from '../modules/utils'
include { blast } from '../modules/blast'
include { annotation_inputs } from '../modules/downloads'
include { uncalled_strata; uncalled_table; annotation_classes } from '../modules/investigate'

// The T2T annotation is used with --annotation, or when either annotation file is given as a local path
def annotation_enabled() {
    return params.annotation || [params.annotation_repeatmasker, params.annotation_censat].any{ v -> v && !v.toString().contains('://') }
}

// The methods enabled, by the name that labels them in all outputs
def enabled_methods() {
    return ["charon", "charon_host_only", "deacon", "deacon_sensitive", "nohuman", "nohuman_r2"].findAll{ name -> params[name] }
}

// Runs every enabled method on every sample, then evaluates them all the same way. Each method gives
// [id, method, kept reads, host sample, report]: the reads it calls host are reduced to a read-id list and a sample
// to map inside its own task (host_reduce in modules/utils.nf), as keeping them all costs about a copy of the input
// per method per sample for the length of the run. Everything after that is one call per step for all methods, with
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
    // the annotation classes of T2T (--annotation: --annotation_repeatmasker, --annotation_censat, downloaded once
    // when URLs, modules/downloads.nf), or a placeholder
    def no_annotation = file("${projectDir}/assets/NO_FILE", checkIfExists: true)
    if (annotation_enabled()) {
        annotation_inputs()
        annotation_classes(annotation_inputs.out.files.map{ files -> files[0] }, annotation_inputs.out.files.map{ files -> files[1] }, ref_bed)
        annotation = annotation_classes.out.classes
    } else {
        annotation = channel.value(no_annotation)
    }

    classified = channel.empty()
    unclassified = channel.empty()
    charon_reports = channel.empty()
    if (params.charon || params.charon_host_only) {
        charon(fastq_ch, refs)
        classified = classified.mix(charon.out.classified)
        unclassified = charon.out.unclassified
        charon_reports = charon.out.classified.map{ id, method, _kept, _host_sample, report -> [id, method, report] }
    }
    // deacon and nohuman write two FASTQ sets; their report is made from the microbial set and the host read ids
    two_sets = channel.empty()
    if (params.deacon || params.deacon_sensitive) {
        deacon(fastq_ch)
        two_sets = two_sets.mix(deacon.out)
    }
    if (params.nohuman || params.nohuman_r2) {
        nohuman(fastq_ch)
        two_sets = two_sets.mix(nohuman.out)
    }
    collect_classifications(two_sets)
    classified = classified.mix(collect_classifications.out)

    if (params.publish_reads) {
        publish_reads(classified.map{ id, method, kept, host_sample, report -> [id, method, "microbial", kept] }
                        .mix(unclassified.map{ id, method, reads -> [id, method, "unclassified", reads] }))
    }

    reports = classified.map{ id, method, kept, host_sample, report -> [id, method, report] }
    minimap2_microbial(classified.map{ id, method, kept, host_sample, report -> [id, method, kept] }, refs)
    map_host(classified.map{ id, method, kept, host_sample, report -> [id, method, host_sample] }, refs)
    mapped = reports.join(map_host.out, by: [0, 1]).join(minimap2_microbial.out.sam, by: [0, 1])

    // BLAST runs once for all samples and methods; every [id, method] gets a result file, empty if it had no queries
    candidates = channel.empty()
    if (params.evaluate_microbial) {
        kept_reads = classified.map{ id, method, kept, host_sample, report -> [id, method, kept] }
        extract_microbial_host_hits(minimap2_microbial.out.sam.join(kept_reads, by: [0, 1]), ref_bed)
        candidates = extract_microbial_host_hits.out

        // Truth check (samples with a truth table): the reads with non-human truth that any method did not keep are
        // mapped (all of them) and BLASTed under the same scope as the kept reads, as the label truth_check
        truth_not_kept(reports.combine(truth_ch, by: 0))
        truth_ids = truth_not_kept.out.groupTuple()
        extract_truth_check_reads(truth_ids.join(fastq_ch))
        minimap2_truth_check(extract_truth_check_reads.out, refs)
        extract_truth_check_queries(minimap2_truth_check.out.sam.join(extract_truth_check_reads.out, by: [0, 1]), ref_bed)

        // Charon's uncalled reads (held back, not released): all mapped as the kept reads are, and a seeded sample
        // stratified by confidence band x uncalled reason BLASTed (--blast_uncalled_per_stratum), as the label
        // <method>_uncalled
        uncalled_reads = unclassified.map{ id, method, reads -> [id, "${method}_uncalled".toString(), reads] }
        minimap2_uncalled(uncalled_reads, refs)
        extract_uncalled_queries(minimap2_uncalled.out.sam.join(uncalled_reads, by: [0, 1]), ref_bed)
        uncalled_strata(charon_reports.combine(read_qualities.out, by: 0))

        blast(extract_microbial_host_hits.out.mix(extract_truth_check_queries.out).mix(extract_uncalled_queries.out),
              read_qualities.out, uncalled_strata.out)
        blast.out.results
            .branch{ _id, label, _f ->
                truth: label == "truth_check"
                uncalled: label.endsWith("_uncalled")
                methods: true
            }
            .set{ blast_branched }
        blast_results = blast_branched.methods
        truth_check_table(truth_ids.join(truth_ch)
                            .join(minimap2_truth_check.out.sam.map{ id, _label, sam -> [id, sam] })
                            .join(blast_branched.truth.map{ id, _label, f -> [id, f] })
                            .join(read_qualities.out), ref_bed, annotation)
        uncalled_table(charon_reports
                         .join(minimap2_uncalled.out.sam.map{ id, label, sam -> [id, label.replaceFirst(/_uncalled$/, ''), sam] }, by: [0, 1])
                         .join(blast_branched.uncalled.map{ id, label, f -> [id, label.replaceFirst(/_uncalled$/, ''), f] }, by: [0, 1])
                         .combine(read_qualities.out, by: 0), ref_bed, annotation)
    } else {
        def no_blast = file("${projectDir}/resources/NO_BLAST", checkIfExists: true)
        blast_results = reports.map{ id, method, report -> [id, method, no_blast] }
    }

    // sequence complexity of the reads each method kept, or a placeholder
    if (params.kept_complexity) {
        kept_read_complexity(classified.map{ id, method, kept, host_sample, report -> [id, method, kept] })
        complexity = kept_read_complexity.out
    } else {
        def no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)
        complexity = reports.map{ id, method, report -> [id, method, no_file] }
    }

    // [id, method, report, host_sam, host_sampled_ids, microbial_sam, blast_result, complexity, read_quals]
    evaluate_summary(mapped.join(blast_results, by: [0, 1]).join(complexity, by: [0, 1])
                        .combine(read_qualities.out, by: 0), ref_bed, annotation)

    emit:
    // [id, method] once a method has classified and mapped a sample. Slots are freed on this, not on the summary,
    // which waits for the pooled BLAST of all samples and so for every sample to pass the gate.
    done = mapped.map{ row -> [row[0], row[1]] }
    // for a dataset's own analysis after this one (workflows/hprc_donors.nf): [id, method, reads] of each method's
    // investigated kept reads (BLAST candidates; empty without --evaluate_microbial), the mapping index, read qualities
    candidates = candidates
    refs = refs
    read_quals = read_qualities.out
}
