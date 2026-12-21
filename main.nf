include { bam_to_fastq; stage_fastq; shuffle_fastq; resolve_path; input_rows } from './modules/utils'
include { evaluate_dehosting; enabled_methods } from './modules/evaluate_dehosting'
include { throttle_samples; release_finished_samples } from './modules/gate'
include { blast_fasta } from './workflows/blast_fasta'
include { hprc_donors } from './workflows/hprc_donors'
include { build_mixtures } from './workflows/build_mixtures'
include { validateParameters; paramsHelp } from 'plugin/nf-schema'

// Without a declared type, a command-line value is a string (`--charon false` would be true). Defaults are in
// conf/params.config.
params {
    help: Boolean
    charon: Boolean
    charon_host_only: Boolean
    deacon: Boolean
    deacon_sensitive: Boolean
    nohuman: Boolean
    nohuman_r2: Boolean
    evaluate_host: Boolean
    evaluate_microbial: Boolean
    publish_reads: Boolean
    map_unclassified: Boolean
    blast_nonhuman: Boolean
    blast_unmapped: Boolean
    kept_complexity: Boolean
    blast_cache: Boolean
    reset_slots: Boolean
    eager_cleanup: Boolean
    s3_anonymous: Boolean
    keep_downloads: Boolean
    annotation: Boolean
    hprc_donors: Boolean
    max_downloads: Integer
    max_cpus: Integer
    shuffle_seed: Integer
    host_eval_reads: Integer
    max_concurrent_samples: Integer
    slot_timeout: Integer
    blast_max_targets: Integer
    blast_threads: Integer
    blast_chunk_reads: Integer?
    blast_max_reads: Integer?
    blast_filtered_per_stratum: Integer
    blast_uncalled_per_stratum: Integer
    uncalled_confidence_edges: String
    charon_guard_compression: Float?
    charon_guard_unique_prop: Float?
    blast_skip_methods: String?
    blast_min_cov: Float?
    blast_min_pident: Float?
    blast_task: String?
    truth_human_labels: String
    min_eval_qual: Float
    min_eval_length: Integer
    leak_min_aligned_prop: Float
    leak_min_mapq: Integer
    blast_bitscore_ratio: Float
    mix_metagenomes: Boolean
}

// A FASTQ of the samplesheet. With --keep_downloads a URL is downloaded once into <store_dir>/downloads and kept,
// rather than staged in the work directory (where eager cleanup removes it).
def input_fastq(String f) {
    return file(params.keep_downloads ? resolve_path(f) : f, type: "file", checkIfExists: true)
}

workflow stage_remote {
    take:
    fastq_ch

    main:
    fastq_ch.branch{ id, f ->
                remote: (f instanceof List ? f : [f]).any{ it.toUri().scheme != 'file' }
                local: true
            }
            .set{ branched }
    stage_fastq(branched.remote)
    out = branched.local.mix(stage_fastq.out)

    emit:
    out
}

// Shuffles the samples in shuffle_ids (the samplesheet rows with shuffle true) and passes the rest through
workflow shuffle_selected {
    take:
    fastq_ch
    shuffle_ids

    main:
    fastq_ch.branch{ id, f ->
                shuffle: id in shuffle_ids
                keep: true
            }
            .set{ branched }
    shuffle_fastq(branched.shuffle)
    out = branched.keep.mix(shuffle_fastq.out)

    emit:
    out
}

// The pipeline: every enabled method on every sample of --input, then the evaluation
workflow evaluate_samples {
    main:
    if (!params.input) {
        error "Give a samplesheet with --input: sample_id, then fastq_1 (and fastq_2 for pairs) or bam (a BAM/CRAM, with paired true if it holds pairs), and optionally shuffle (see README.md)."
    }
    // without --db / --db_host_only, the prebuilt indexes are fetched from Zenodo
    if (params.charon && !params.db && !(params.charon_index in ["big", "small"])) {
        error "--charon_index must be big or small (the prebuilt index fetched when --db is not given)."
    }
    // also refuses mixed single-end / paired samples, and pairs without --read_type illumina
    def rows = input_rows()
    def is_bam = rows.collectEntries{ row -> [row.id, row.bam != null] }
    def paired = rows.collectEntries{ row -> [row.id, row.paired] }
    def shuffle_ids = rows.findAll{ row -> row.shuffle }.collect{ row -> row.id }

    channel.fromList(rows)
        .map{ row ->
            def reads = row.bam ? file(row.bam, type: "file", checkIfExists: true) :
                        row.fastq_2 ? [input_fastq(row.fastq_1), input_fastq(row.fastq_2)] : input_fastq(row.fastq_1)
            [row.id, reads]
        }
        .set{ sample_ch }
    throttle_samples(sample_ch)
    throttle_samples.out
        .branch{ id, f ->
            bam: is_bam[id]
            fastq: true
        }
        .set{ gated }

    // a BAM/CRAM is converted to FASTQ and FASTQ given as URLs are downloaded once; then any sample, whatever its
    // input, is shuffled if its row asks
    cram_ref = params.cram_ref ? file(resolve_path(params.cram_ref), type: "file", checkIfExists: true) : file("${projectDir}/assets/NO_FILE", checkIfExists: true)
    bam_to_fastq(gated.bam.map{ id, bam -> [id, bam, paired[id]] }, cram_ref)
    stage_remote(gated.fastq)
    shuffle_selected(bam_to_fastq.out.fastq.mix(stage_remote.out), shuffle_ids)

    // the truth table of each sample that has one (truth check, modules/evaluate_dehosting.nf)
    truth_ch = channel.fromList(rows.findAll{ row -> row.truth })
        .map{ row -> [row.id, file(resolve_path(row.truth.toString()), type: "file", checkIfExists: true)] }
    evaluate_dehosting(shuffle_selected.out, truth_ch)
    // HPRC donor analysis (dataset-specific; workflows/hprc_donors.nf): --hprc_donors, or --donor_assemblies
    if (params.hprc_donors || params.donor_assemblies) {
        hprc_donors(rows.collect{ row -> row.id }, evaluate_dehosting.out.candidates, evaluate_dehosting.out.refs,
                    evaluate_dehosting.out.read_quals)
    }
    release_finished_samples(evaluate_dehosting.out.done, enabled_methods().size())
}

// With --mix_metagenomes, only the mixture build (workflows/build_mixtures.nf); with --fasta_csv, only the BLAST step on
// the FASTA files it lists (workflows/blast_fasta.nf); otherwise the pipeline.
// Leftover slots from a killed run would block this one. Use a separate --slot_dir per concurrent pipeline.
workflow {
    main:
    if (params.help) {
        // the parameters, from nextflow_schema.json
        log.info paramsHelp([command: "nextflow run main.nf -profile docker --input samples.csv --charon true --deacon true --nohuman true --evaluate_host true --evaluate_microbial true --blast_db /db/blast/core_nt --store_dir \$PWD/store_dir --outdir results"])
    } else {
        // the parameters against nextflow_schema.json (types, choices, files), before anything starts
        validateParameters()
        if (params.reset_slots) file(params.slot_dir).deleteDir()

        if (params.mix_metagenomes) {
            build_mixtures()
        } else if (params.fasta_csv) {
            blast_fasta()
        } else {
            evaluate_samples()
        }
    }

    // the version of each tool, as reported by the processes that ran it
    channel.topic("versions")
        .map{ process, tool, version -> "${tool}: ${version.toString().trim()}".toString() }
        .unique()
        .collectFile(name: "software_versions.yml", storeDir: params.tracedir, newLine: true, sort: true)

    onComplete:
    if (params.reset_slots) file(params.slot_dir).deleteDir()
    // a failed per-sample task is ignored so that the other samples carry on (conf/base.config); say so, as its sample
    // and method then have no summary and the pooled totals are over fewer samples for that method
    if (workflow.stats.ignoredCount > 0) {
        log.warn "${workflow.stats.ignoredCount} task(s) failed and were ignored, so some samples or methods have no summary. Check execution_trace.txt (status FAILED) before using the totals; analysis/combine_summaries.py lists what is missing."
    }
}
