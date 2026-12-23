#!/usr/bin/env nextflow

/*
 * Replicate metagenomes whose human component has a tail (modules/mixtures.nf). main.nf runs this
 * instead of the pipeline when --mix_metagenomes is given. The human component is the donors of
 * --input, each drawn to --mixture_human_bases and cleaned of the EBV, fungi and Mycoplasma of
 * --refs; the microbial background is Zymo (real) plus FDA-ARGOS bacteria and RefSeq viruses
 * (simulated), kept as separate truth labels so the real and simulated halves can be compared.
 *
 * Each replicate gets --mixture_samples_per_replicate donors, used once across all replicates and
 * dealt so that every replicate holds a spread of chemistries. Outputs go to <outdir>/mixtures:
 * one FASTQ, one read2truth.tsv and one composition.tsv per replicate, and mixtures.csv, which is
 * a samplesheet the pipeline can then be pointed at with --input.
 *
 * A donor's cleaned component is kept in <store_dir>/mixtures/human and is looked for BEFORE
 * anything is staged, so a donor already drawn costs nothing on a later run -- it is not merely a
 * skipped task, it is a donor whose BAM is never fetched. That matters because --eager_cleanup
 * removes the work directories of finished samples, so a previous pipeline run's converted reads
 * are usually gone.
 *
 * The HPRC BAMs are in a public S3 bucket, so pass --s3_anonymous true unless AWS credentials
 * are configured: without it Nextflow tries an authenticated read and the donors stall rather
 * than fail.
 *
 *   nextflow run main.nf -profile conda --mix_metagenomes --input manifests/human_nanopore.csv \
 *     --s3_anonymous true --refs <T2T_ref_plus_EBV_fungi_mycoplasma.fa.gz> \
 *     --store_dir $PWD/store_dir --outdir mixtures_out
 */

include { bam_to_fastq; resolve_path; input_rows } from '../modules/utils'
include { download as download_mixture_source; url_name; is_url; recorded_md5;
          warn_unrecorded } from '../modules/fetch'
include { subsample_component; stream_donor_draw; streamable_url; map_to_reference;
          drop_contaminants; mix_replicate } from '../modules/mixtures'
include { deal_into_replicates; replicate_name; human_component_key; human_component_file } from '../modules/mixtures'

// Which chemistry each donor was sequenced with, so the deal can spread them. Taken from
// --mixture_donor_metadata (a CSV with sample_id and basecaller columns, e.g. the HPRC manifest).
// Without it every donor is "unknown", the deal is still round robin, and the chemistries land
// wherever the manifest order puts them -- so the figures can still be made, but a replicate may
// hold three donors of one chemistry.
// The donor's total bases, from the manifest's total_gbp. A stream cannot be counted before it is
// drawn from, so a donor without this falls back to staging.
def donor_total_bases() {
    if (!params.mixture_donor_metadata)
        return [:]
    def source = file(resolve_path(params.mixture_donor_metadata.toString()))
    if (!source.exists())
        return [:]
    def rows = source.splitCsv(header: true, quote: '"')
    if (!rows || !rows[0].containsKey('total_gbp'))
        return [:]
    def numeric = rows.findAll{ row -> row.sample_id && row.total_gbp ==~ /\s*[0-9]*\.?[0-9]+\s*/ }
    def skipped = rows.findAll{ row -> row.sample_id && row.total_gbp && !(row in numeric) }
    if (skipped)
        log.warn "mixtures: total_gbp is not a number for ${skipped.collect{ row -> row.sample_id }.join(', ')}; " +
                 "those donors will be staged rather than streamed"
    return numeric.collectEntries{ row ->
        [row.sample_id, ((row.total_gbp.trim() as BigDecimal) * 1000000000).longValue()] }
}

def donor_chemistry() {
    if (!params.mixture_donor_metadata)
        return [:]
    def source = file(resolve_path(params.mixture_donor_metadata.toString()))
    if (!source.exists()) {
        log.warn "mixtures: --mixture_donor_metadata ${source} not found; the deal cannot spread " +
                 "the chemistries and a replicate may hold three donors of one"
        return [:]
    }
    def rows = source.splitCsv(header: true, quote: '"')
    if (!rows || !rows[0].containsKey('sample_id')) {
        log.warn "mixtures: ${source} has no sample_id column; chemistries will not be spread"
        return [:]
    }
    return rows.collectEntries{ row ->
        def parts = ['instrument', 'basecaller', 'basecaller_version']
            .findAll{ column -> row.containsKey(column) }
            .collect{ column -> row[column] }
            .findAll{ value -> value }
        [(row.sample_id): parts ? parts.join('_') : 'unknown']
    }
}

// The microbial read sets: every URL downloaded once into <store_dir>/mixture_sources, every
// local path used as it is, and the two mixed into one [label, file] channel. This is one call
// with a channel of all three rather than a call per source -- a process may be invoked only once
// in a DSL2 workflow, and wrapping it in a sub-workflow does not change that, it just moves where
// the second call happens. Downloading once also matters in its own right: the bacterial set is
// 12 GB, and staging it per replicate would fetch it --mixture_replicates times.
workflow mixture_sources {
    main:
    def wanted = [["zymo", params.mixture_zymo_reads],
                  ["argos", params.mixture_argos_reads],
                  ["virus", params.mixture_virus_reads]]
    def urls = wanted.findAll{ row -> row[1] && is_url(row[1]) }
    def local = wanted.findAll{ row -> !(row[1] && is_url(row[1])) }
    if (local.any{ row -> !row[1] })
        error "Give every microbial read set: --mixture_zymo_reads, --mixture_argos_reads and " +
              "--mixture_virus_reads (a URL, downloaded once, or a path)."
    // none of these three publishes an md5, so without one recorded the download is not checked:
    // a truncated transfer or a 404 body is stored under the right name and fails later, in
    // subsample_component, as a gzip error that says nothing about where it came from
    def subdir = workflow.stubRun ? "mixture_sources/stub" : "mixture_sources"
    warn_unrecorded("mixtures", urls.collect{ row ->
        def name = url_name(row[1].toString())
        [name, row[1].toString(), recorded_md5(name)] }, subdir)
    download_mixture_source(channel.fromList(urls.collect{ row ->
        def name = url_name(row[1].toString())
        [row[0], subdir, row[1].toString(), recorded_md5(name), name] }))
    out = download_mixture_source.out.mix(channel.fromList(local.collect{ row ->
        [row[0], file(resolve_path(row[1].toString()), type: "file", checkIfExists: true)] }))

    emit:
    out
}

// A donor's reads, as a path to stage rather than a file to open now.
//
// A remote path is NOT checked for existence here. Checking is a round trip per donor before any
// task can start, and under -stub it is the only work the run does: 30 HPRC BAMs on S3 is where a
// stub run appears to hang rather than fail, because the microbial side has no such dependency
// and runs to completion beside it. Staging reports a wrong path soon enough.
//
// resolve_path is not used on a remote path either. Its URL branch copies the file into
// <store_dir>/downloads to return a local path, which is right for a reference and wrong for an
// HPRC BAM of ~100 GB that bam_to_fastq is about to stream anyway. A remote FASTQ follows
// --keep_downloads, as the pipeline's own input_fastq does.
def donor_reads(Map row) {
    def text = (row.bam ?: row.fastq_1).toString()
    if (!text.contains('://'))
        return file(text, type: "file", checkIfExists: true)
    // A stub run is there to exercise the graph, not the storage backend. Naming a remote path
    // means initialising its filesystem provider, and for s3:// that is the AWS credential chain:
    // off EC2, with no credentials and aws.client.anonymous false, it ends at the instance
    // metadata endpoint and blocks there. That happens while the channel is being built, on the
    // main thread, before any task exists -- so the run sits with the human branch showing no
    // tasks at all while the microbial branch, which depends on none of it, finishes beside it.
    if (workflow.stubRun)
        return file("${projectDir}/assets/NO_FILE")
    return file(!row.bam && params.keep_downloads ? resolve_path(text) : text)
}

workflow build_mixtures {
    main:
    if (!params.input)
        error "Give the donors with --input: the samplesheet whose reads become the human " +
              "component (sample_id, then bam or fastq_1)."

    def replicates = params.mixture_replicates as int
    def per_replicate = params.mixture_samples_per_replicate as int
    def seed = params.mixture_seed as int

    // --- which donor goes in which replicate ---------------------------------------------------
    def rows = input_rows()
    def chemistry = donor_chemistry()
    def assignment = deal_into_replicates(
        rows.collect{ row -> [id: row.id, chemistry: chemistry[row.id] ?: 'unknown'] },
        per_replicate, replicates, seed)
    def dealt = rows.findAll{ row -> assignment.containsKey(row.id) }

    // --- the donors whose component is already built -------------------------------------------
    def built = dealt.findAll{ row -> human_component_file(row.id).exists() }
    def to_build = dealt.findAll{ row -> !human_component_file(row.id).exists() }
    log.info "mixtures: ${dealt.size()} donors over ${replicates} replicates; " +
             "${built.size()} component(s) already in ${params.store_dir}/mixtures/human, " +
             "${to_build.size()} to build"

    def ready = channel.fromList(built.collect{ row ->
        [replicate_name(assignment[row.id] + 1), 'human', human_component_key(row.id),
         human_component_file(row.id)] })

    // --- the ones that have to be built -------------------------------------------------------
    def no_reads = to_build.findAll{ row -> !row.bam && !row.fastq_1 }
    if (no_reads)
        error "No reads for ${no_reads.size()} donor(s) of --input, e.g. ${no_reads[0].id}: " +
              "each needs a bam or a fastq_1."

    // A donor whose reads are a BAM and whose total bases are known is streamed: samtools reads
    // the BAM over https and the draw is taken from the pipe, so neither the BAM nor the FASTQ it
    // unpacks to is ever written. Staging them instead costs ~26 GB of disk per donor to keep
    // 1 Gbp. Anything else -- a FASTQ donor, or a BAM with no total_gbp in the metadata -- still
    // goes the staged way, because a stream cannot be counted before it is drawn from.
    def totals = donor_total_bases()
    def streamed = to_build.findAll{ row -> row.bam && totals[row.id] }
    def staged_rows = to_build.findAll{ row -> !(row.bam && totals[row.id]) }
    if (staged_rows && totals)
        log.info "mixtures: ${streamed.size()} donor(s) streamed, ${staged_rows.size()} staged " +
                 "(no total_gbp, or reads given as fastq)"

    stream_donor_draw(channel.fromList(streamed.collect{ row ->
        [replicate_name(assignment[row.id] + 1), 'human', human_component_key(row.id),
         streamable_url(row.bam.toString()), totals[row.id], params.mixture_human_bases,
         seed + row.id.hashCode()] }))

    def is_bam = staged_rows.collectEntries{ row -> [row.id, row.bam != null] }
    def paired = staged_rows.collectEntries{ row -> [row.id, row.paired] }
    channel.fromList(staged_rows.collect{ row -> [row.id, donor_reads(row)] })
        .branch{ id, _reads ->
            bam: is_bam[id]
            fastq: true
        }
        .set{ staged }

    def cram_ref = params.cram_ref ? file(resolve_path(params.cram_ref), type: "file", checkIfExists: true)
                                   : file("${projectDir}/assets/NO_FILE", checkIfExists: true)
    bam_to_fastq(staged.bam.map{ id, bam -> [id, bam, paired[id]] }, cram_ref)

    def human_jobs = bam_to_fastq.out.fastq.mix(staged.fastq).map{ id, reads ->
        [replicate_name(assignment[id] + 1), 'human', human_component_key(id), reads,
         params.mixture_human_bases, seed + id.hashCode()] }

    // --- the microbial background --------------------------------------------------------------
    def targets = [zymo: params.mixture_zymo_bases, argos: params.mixture_argos_bases,
                   virus: params.mixture_virus_bases]
    def microbial_jobs = mixture_sources().combine(channel.fromList((1..replicates).toList()))
        .map{ label, reads, r ->
            def replicate = replicate_name(r)
            def target = targets[label]
            [replicate, label, "${label}.${replicate}.${target}", reads, target,
             seed + r * 1000 + label.hashCode()]
        }

    // one call: a process may be invoked only once in a DSL2 workflow
    def drawn = subsample_component(human_jobs.mix(microbial_jobs))
    drawn.reads.mix(stream_donor_draw.out.reads).branch{ _replicate, label, _key, _reads ->
            human_part: label == 'human'
            microbial_part: true
        }
        .set{ split }

    def refs = file(resolve_path(params.refs), type: "file", checkIfExists: true)
    def ref_bed = file(resolve_path(params.ref_bed), type: "file", checkIfExists: true)
    def cleaned = drop_contaminants(map_to_reference(split.human_part, refs), ref_bed)

    // --- mix ------------------------------------------------------------------------------------
    def parts = ready.mix(cleaned.reads).mix(split.microbial_part)
        .map{ replicate, label, _key, reads -> [replicate, label, reads] }
        .groupTuple()
        .map{ replicate, labels, reads ->
            def specs = [labels, reads].transpose().collect{ pair -> "${pair[0]}:parts/${pair[1].name}" }
            [replicate, specs, reads]
        }

    def mixed = mix_replicate(parts)

    // a samplesheet the pipeline can be pointed straight at, naming the published copies
    mixed.mixture
        .map{ replicate, fastq, truth ->
            "${replicate},${params.outdir}/mixtures/${fastq.name},,,false,true," +
            "${params.outdir}/mixtures/${truth.name}\n" }
        .collectFile(name: 'mixtures.csv', storeDir: "${params.outdir}/mixtures", sort: true,
                     seed: "id,fastq_1,fastq_2,bam,paired,shuffle,truth\n")

    emit:
    mixture = mixed.mixture
    composition = mixed.composition
}
