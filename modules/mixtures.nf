// Build replicate metagenomes whose human component has a tail.
//
// Hall's artificial dataset leaks no human reads through Charon, so sweeping a threshold over it
// measures a handful of reads near a boundary rather than a rate. The reason is in the data: its
// human component is real, but it is R10.4 only and everything under 500 bp was removed before
// release. Our own HPRC analysis puts the leaks in exactly those two populations -- R9 chemistry,
// and reads between 140 and 500 bp.
//
// So the human component here is real HPRC reads across all three chemistries, filtered at Q7/140
// rather than 500 bp, mixed into a microbial background about half real (Zymo) and half simulated
// (FDA-ARGOS bacteria, RefSeq viruses). Truth is by construction: a read's label is the component
// it was drawn from. The truth table is written in Hall's read2truth format, so
// analysis/score_hall_truth.py scores these datasets unchanged.
//
// Each replicate takes --mixture_samples_per_replicate different donors, drawn without replacement
// across replicates, so the replicates differ by individual as well as by draw. That is a stronger
// kind of replication than resampling one pool, and it means the spread between replicates
// includes between-donor variation -- which is what we want to quote, and should be said.
//
// Zymo and the simulated sets keep separate truth labels rather than collapsing to "microbial",
// so the real and simulated halves of the background can be compared against each other.

// Draw a target number of usable bases. Filtering happens during the draw, not after: a human
// sample carries a short low-quality tail that a simulated microbial set does not, so drawing
// 1 Gbp from each and filtering afterwards would leave the human component the smaller one and
// the mixture would not be 50/50.
process subsample_component {
    label "process_single"
    label "process_long"
    tag "${name} -> ${target}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(key), val(name), path(reads, stageAs: "in/*"), val(target), val(seed)

    output:
    tuple val(key), val(name), path("${name}.sub.fq.gz"), emit: reads
    path "${name}.sub.json", emit: stats

    script:
    """
    subsample_reads.py \\
      --target_bases '${target}' \\
      --seed ${seed} \\
      --min_quality ${params.mixture_min_quality} \\
      --min_length ${params.mixture_min_length} \\
      --stats '${name}.sub.json' \\
      -o '${name}.sub.fq.gz' \\
      ${reads}
    """

    stub:
    """
    echo -n | gzip > '${name}.sub.fq.gz'
    echo '{"stub": true}' > '${name}.sub.json'
    """
}

// Where each human read sits in --refs, so the EBV of the cell lines (and the fungi and Mycoplasma
// --refs carries) can be taken out of a component whose truth will be "human".
process map_to_reference {
    label "process_medium"
    label "process_long"
    tag "${name}"
    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"

    input:
    tuple val(key), val(name), path(reads)
    path refs

    output:
    tuple val(key), val(name), path(reads), path("${name}.refs.sam.gz")

    script:
    """
    minimap2 -ax map-ont --secondary=no --sam-hit-only -t ${task.cpus} ${refs} ${reads} \\
      | gzip > '${name}.refs.sam.gz'
    """

    stub:
    """
    echo -n | gzip > '${name}.refs.sam.gz'
    """
}

process drop_contaminants {
    label "process_single"
    label "process_long"
    tag "${name}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'
    publishDir "${params.outdir}/mixtures/components", mode: 'copy', pattern: "*.json"

    input:
    tuple val(key), val(name), path(reads), path(sam)
    path ref_bed

    output:
    tuple val(key), val(name), path("${name}.clean.fq.gz"), emit: reads
    path "${name}.contaminants.json", emit: stats

    script:
    """
    drop_contaminants.py \\
      --sam '${sam}' \\
      --ref_bed '${ref_bed}' \\
      --stats '${name}.contaminants.json' \\
      -o '${name}.clean.fq.gz' \\
      ${reads}
    """

    stub:
    """
    echo -n | gzip > '${name}.clean.fq.gz'
    echo '{"stub": true}' > '${name}.contaminants.json'
    """
}

// One replicate: the human components and the microbial ones, with a truth table and the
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

// Deal the donors into replicates, keeping the chemistries spread evenly rather than letting one
// replicate fill up with R9 2021. Each donor is used once, so replicates differ by individual as
// well as by draw -- which means the spread between replicates carries between-donor variation,
// and that is what should be quoted. Deterministic: the same manifest gives the same deal.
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

workflow build_mixtures {
    take:
    human          // [id, fastq, chemistry]
    zymo           // path or url
    argos          // path or url
    virus          // path or url
    refs           // path
    ref_bed        // path

    main:
    def replicates = params.mixture_replicates as int
    def per_replicate = params.mixture_samples_per_replicate as int
    def seed = params.mixture_seed as int

    // --- which donors go in which replicate ----------------------------------------------------
    def human_jobs = human
        .map{ id, fastq, chemistry -> [id: id, fastq: fastq, chemistry: chemistry ?: "unknown"] }
        .toSortedList{ a, b -> a.id <=> b.id }
        .map{ samples -> [samples, deal_into_replicates(samples, per_replicate, replicates, seed)] }
        .flatMap{ samples, assignment ->
            samples.findAll{ sample -> assignment.containsKey(sample.id) }.collect{ sample ->
                def replicate = replicate_name(assignment[sample.id] + 1)
                [replicate, "${replicate}.human.${sample.id}", sample.fastq,
                 params.mixture_human_bases, seed + sample.id.hashCode()]
            }
        }

    // --- one draw of each microbial set per replicate -------------------------------------------
    def recipe = [["zymo", zymo, params.mixture_zymo_bases],
                  ["argos", argos, params.mixture_argos_bases],
                  ["virus", virus, params.mixture_virus_bases]]

    def microbial_jobs = channel.fromList((1..replicates).toList()).flatMap{ r ->
        def replicate = replicate_name(r)
        recipe.collect{ entry ->
            def (label, path, target) = entry
            [replicate, "${replicate}.${label}", file(path), target,
             seed + r * 1000 + label.hashCode()]
        }
    }

    // one call, because a process may be invoked only once in a DSL2 workflow
    def drawn = subsample_component(human_jobs.mix(microbial_jobs))
    def split = drawn.reads.branch{ _key, name, _reads ->
        human_part: name.contains('.human.')
        microbial_part: true
    }

    // only the human component needs the contaminants taken out
    def human_clean = drop_contaminants(
        map_to_reference(split.human_part, refs), ref_bed)

    // --- mix -----------------------------------------------------------------------------------
    // a read's truth label is its component name with the replicate and donor stripped:
    // rep01.human.HG00438 -> human, rep01.zymo -> zymo
    def parts = human_clean.reads.mix(split.microbial_part)
        .map{ replicate, name, reads -> [replicate, name.tokenize('.')[1], reads] }
        .groupTuple()
        .map{ replicate, labels, reads ->
            def specs = [labels, reads].transpose().collect{ pair ->
                "${pair[0]}:parts/${pair[1].name}"
            }
            [replicate, specs, reads]
        }

    def mixed = mix_replicate(parts)

    // a manifest the evaluation pipeline can be pointed straight at, naming the published copies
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
