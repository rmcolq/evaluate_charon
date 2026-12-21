// The steps that build a replicate metagenome. workflows/build_mixtures.nf wires them together.
//
// Hall's artificial dataset leaks no human reads through Charon, so sweeping a threshold over it
// measures a handful of reads near a boundary rather than a rate. Its human component is real, but
// it is R10.4 only and everything under 500 bp was removed before release -- and our own HPRC
// analysis puts the leaks in exactly those two populations: R9 chemistry, and reads between 140
// and 500 bp.
//
// So the human component here is real HPRC reads across all three chemistries, filtered at Q7/140
// rather than 500 bp, against a background about half real (Zymo) and half simulated (FDA-ARGOS
// bacteria, RefSeq viruses). Truth is by construction -- a read's label is the component it was
// drawn from -- and is written in Hall's read2truth format, so analysis/score_hall_truth.py scores
// the result unchanged. The microbial labels stay separate rather than collapsing to "microbial",
// so the real and simulated halves can be compared against each other.
//
// Every draw is keyed by what identifies it rather than by which replicate it lands in, and kept
// under <store_dir>/mixtures. A donor's component therefore survives changing the number of
// replicates, and survives eager cleanup, which removes the work directories of finished samples.

// Draw a target number of usable bases. Filtering happens during the draw, not after: a human
// sample carries a short low-quality tail that a simulated microbial set does not, so drawing
// 1 Gbp from each and filtering afterwards would leave the human component the smaller one and
// the mixture would not be 50/50.
// A stub run keeps its placeholders apart from the real store. storeDir cannot tell a stub output
// from a real one, so a -stub run against the real store fills it with empty files and the next
// real run finds every component already built and "completes" in seconds on them.
process subsample_component {
    label "process_single"
    label "process_long"
    tag "${key}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'
    storeDir { "${params.store_dir}/mixtures${workflow.stubRun ? '/stub' : ''}/draws" }

    input:
    tuple val(replicate), val(label), val(key), path(reads, stageAs: "in/*"), val(target), val(seed)

    output:
    tuple val(replicate), val(label), val(key), path("${key}.sub.fq.gz"), emit: reads
    path "${key}.sub.json", emit: stats

    script:
    """
    cp ${reads} "reads.${reads.extension}"
    subsample_reads.py \\
      --target_bases '${target}' \\
      --seed ${seed} \\
      --min_quality ${params.mixture_min_quality} \\
      --min_length ${params.mixture_min_length} \\
      --stats '${key}.sub.json' \\
      -o '${key}.sub.fq.gz' \\
      "reads.${reads.extension}"
    rm "reads.${reads.extension}"
    """

    stub:
    """
    echo -n | gzip > '${key}.sub.fq.gz'
    echo '{"stub": true}' > '${key}.sub.json'
    """
}

// A donor's draw taken straight from the BAM, with neither the BAM nor its FASTQ landing on disk.
//
// The alternative, which this replaces, was to stage the BAM as a path input and convert it with
// bam_to_fastq: that costs the BAM (16 GB for a typical HPRC donor, by the manifest's size_gb)
// plus the whole FASTQ it unpacks to, in order to keep 1 Gbp. Thirty donors of that is what
// filled a disk.
//
// The URL is a value, not a path, so Nextflow does not stage it, and samtools reads it over
// https through libcurl. Streaming cannot be rewound, so the draw needs the donor's total bases
// up front: the manifest's total_gbp. It is metadata rather than a measurement, so the draw lands
// within a few percent of target; the stats file records what was actually taken.
//
// One long connection per donor, so a transient failure is retried rather than fatal.
process stream_donor_draw {
    label "process_single"
    label "process_long"
    tag "${key}"
    container "community.wave.seqera.io/library/samtools_python_numpy:9f4a0e0d1f5e2a2c"
    storeDir { "${params.store_dir}/mixtures${workflow.stubRun ? '/stub' : ''}/draws" }
    maxForks params.mixture_max_streams
    errorStrategy { task.attempt <= 3 ? 'retry' : 'terminate' }
    maxRetries 3

    input:
    tuple val(replicate), val(label), val(key), val(url), val(total_bases), val(target), val(seed)

    output:
    tuple val(replicate), val(label), val(key), path("${key}.sub.fq.gz"), emit: reads
    path "${key}.sub.json", emit: stats

    script:
    """
    set -o pipefail
    samtools view -u -F 0x900 '${url}' \\
      | samtools fastq - \\
      | subsample_reads.py - \\
          --target_bases '${target}' \\
          --total_bases '${total_bases}' \\
          --seed ${seed} \\
          --min_quality ${params.mixture_min_quality} \\
          --min_length ${params.mixture_min_length} \\
          --stats '${key}.sub.json' \\
          -o '${key}.sub.fq.gz'
    """

    stub:
    """
    echo -n | gzip > '${key}.sub.fq.gz'
    echo '{"stub": true}' > '${key}.sub.json'
    """
}

// Where each human read sits in --refs, so the EBV of the cell lines (and the fungi and Mycoplasma
// --refs carries) can be taken out of a component whose truth will be "human".
process map_to_reference {
    label "process_medium"
    label "process_long"
    tag "${key}"
    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"

    input:
    tuple val(replicate), val(label), val(key), path(reads)
    path refs

    output:
    tuple val(replicate), val(label), val(key), path(reads), path("${key}.refs.sam.gz")

    script:
    """
    minimap2 -ax map-ont --secondary=no --sam-hit-only -t ${task.cpus} ${refs} ${reads} \\
      | gzip > '${key}.refs.sam.gz'
    """

    stub:
    """
    echo -n | gzip > '${key}.refs.sam.gz'
    """
}

// Kept in <store_dir>/mixtures/human: this is the expensive artefact, since producing it means
// fetching and converting the donor's BAM. workflows/build_mixtures.nf looks for it before it
// stages anything, so a donor already drawn costs nothing on a later run.
process drop_contaminants {
    label "process_single"
    label "process_long"
    tag "${key}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'
    storeDir { "${params.store_dir}/mixtures${workflow.stubRun ? '/stub' : ''}/human" }

    input:
    tuple val(replicate), val(label), val(key), path(reads), path(sam)
    path ref_bed

    output:
    tuple val(replicate), val(label), val(key), path("${key}.clean.fq.gz"), emit: reads
    path "${key}.contaminants.json", emit: stats

    script:
    """
    drop_contaminants.py \\
      --sam '${sam}' \\
      --ref_bed '${ref_bed}' \\
      --stats '${key}.contaminants.json' \\
      -o '${key}.clean.fq.gz' \\
      ${reads}
    """

    stub:
    """
    echo -n | gzip > '${key}.clean.fq.gz'
    echo '{"stub": true}' > '${key}.contaminants.json'
    """
}

// One replicate: its human components and its microbial ones, with a truth table and the
// composition as it actually came out rather than as the recipe asked for.
process mix_replicate {
    label "process_single"
    label "process_long"
    tag "${replicate}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'
    publishDir "${params.outdir}/mixtures", mode: 'copy'

    input:
    tuple val(replicate), val(specs), path(reads, stageAs: "parts/*")

    output:
    tuple val(replicate), path("${replicate}.fq.gz"), path("${replicate}.read2truth.tsv"), emit: mixture
    path "${replicate}.composition.tsv", emit: composition

    script:
    def components = specs.collect{ spec -> "--component '${spec}'" }.join(" \\\n      ")
    """
    mix_reads.py \\
      ${components} \\
      --min_quality ${params.mixture_min_quality} \\
      --min_length ${params.mixture_min_length} \\
      --name '${replicate}' \\
      --truth '${replicate}.read2truth.tsv' \\
      --composition '${replicate}.composition.tsv' \\
      -o '${replicate}.fq.gz'
    """

    stub:
    """
    echo -n | gzip > '${replicate}.fq.gz'
    : > '${replicate}.read2truth.tsv'
    printf 'dataset\\tlabel\\tbases_out\\n' > '${replicate}.composition.tsv'
    """
}

def deal_into_replicates(List samples, int per_replicate, int replicates, int seed) {
    // The slots are laid out round robin -- rep1, rep2, ... rep10, rep1, rep2, ... -- and the
    // donors are laid against them in one run across all the chemistries. That is what spreads
    // the chemistries: filling rep1's places, then rep2's, in chemistry order instead leaves 8
    // of 10 replicates holding a single chemistry, and then they are not replicates of the same
    // thing at all. Laying them out this way also makes each replicate's capacity automatic,
    // since every replicate appears exactly per_replicate times.
    def slots = (0..<per_replicate).collectMany{ (0..<replicates).toList() }
    def ordered = samples.groupBy{ sample -> sample.chemistry }.sort().collectMany{ chemistry, group ->
        // a fixed shuffle, so the deal does not depend on the order of the manifest
        def donors = new ArrayList(group.toSorted{ sample -> sample.id })
        Collections.shuffle(donors, new Random(seed + chemistry.hashCode()))
        donors
    }
    def assignment = [:]
    [ordered, slots].transpose().each { pair -> assignment[pair[0].id] = pair[1] }
    if (ordered.size() < slots.size())
        log.warn "mixtures: ${ordered.size()} donors fill only ${ordered.size()} of " +
                 "${slots.size()} slots; some replicates will hold fewer than ${per_replicate}"
    if (ordered.size() > slots.size())
        log.warn "mixtures: ${ordered.size()} donors but only ${slots.size()} slots; " +
                 "${ordered.size() - slots.size()} donor(s) are not used"
    return assignment
}

def replicate_name(int index) {
    return String.format('rep%02d', index)
}

// What a donor's finished human component is called, and where it is kept. The name carries the
// donor and the size of the draw but NOT the replicate, so changing --mixture_replicates reuses
// it rather than drawing again.
// The https form of an s3:// object. The HPRC bucket is public, so reading it over https needs no
// credentials at all, where s3:// would send htslib down the AWS credential chain.
def streamable_url(String url) {
    def m = (url =~ /^s3:\/\/([^\/]+)\/(.+)$/)
    return m ? "https://${m[0][1]}.s3.amazonaws.com/${m[0][2]}" : url
}

def human_component_key(String donor) {
    return "human.${donor}.${params.mixture_human_bases}"
}

def human_component_file(String donor) {
    // the same stub-aware root the processes store into, so a stub run neither sees a real run's
    // components nor claims to reuse them
    def root = "${params.store_dir}/mixtures${workflow.stubRun ? '/stub' : ''}"
    return file("${root}/human/${human_component_key(donor)}.clean.fq.gz")
}
