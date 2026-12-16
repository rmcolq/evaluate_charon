#!/usr/bin/env nextflow

/*
 * BLAST any number of FASTA files in one pooled search: [sample, label, fasta] in, [sample, label, results] out.
 * Each search reads the whole database, so the time is set by the number of searches, not of reads: all files are
 * pooled, and a read is searched once per sample and cached (<store_dir>/blast_cache/<sample>).
 * Result lines are "all", "nonhuman" or "human" (the search) then the BLAST columns, or "failed<TAB>read_id".
 * The BLAST columns (-outfmt 6): qseqid sacc sscinames staxids sstart send evalue pident length bitscore qcovs qstart
 * qend. qstart and qend (where the hit lies on the read) were added last; results cached before then have the first 11
 * and still parse, with no read coordinates. The cache directory does not depend on the columns, so it is still used.
 */

include { blast_task; blast_db_task; blast_search_pident } from './utils'

// The human genome database for the best human hit: --blast_human_db; none with "--blast_human_db none"; unset, the
// human_genome database beside --blast_db if there is one (null otherwise, which the blast workflow refuses for a local
// search). A remote search has none.
def human_db() {
    if (params.blast_human_db == "none")
        return null
    if (params.blast_human_db)
        return params.blast_human_db.toString()
    if (!params.blast_db)
        return null
    def dir = blast_db_parts()[0]
    return blast_db_exists(dir, "human_genome") ? "${dir}/human_genome".toString() : null
}

// The release date of a local BLAST database, YYYY-MM-DD: "last-updated" in the metadata update_blastdb.pl writes
// (<name>-nucl-metadata.json), else the date of its .nal or first .nsq file; "remote" for the remote nt
def blast_db_date(dir, name) {
    if (!params.blast_db)
        return "remote"
    def meta = file("${dir}/${name}-nucl-metadata.json")
    if (meta.exists()) {
        def updated = new groovy.json.JsonSlurper().parse(meta.toFile())?.get("last-updated")?.toString()
        if (updated && updated.length() >= 10)
            return updated.take(10)
    }
    def f = ["${name}.nal", "${name}.00.nsq", "${name}.nsq"].collect{ n -> file("${dir}/${n}") }.find{ g -> g.exists() }
    return f ? new java.text.SimpleDateFormat("yyyy-MM-dd").format(new Date(f.lastModified())) : "unknown"
}

// The cache is outside the task directory, so containers need it mounted (created first, or docker creates it as root)
def blast_cache_root() {
    // one cache per search setting and database release, so results from other settings or releases are not reused:
    // <db name>-<release date>, the task, the search identity, --blast_max_targets, the human database and its release
    // and task. Results without the non-human search (--blast_nonhuman false) are kept apart, as a read's lack of
    // non-human hits means something else there.
    def (dir, name) = params.blast_db ? blast_db_parts() : [null, "nt"]
    def db = "${name}-${blast_db_date(dir, name)}"
    def human = ""
    if (human_db()) {
        def (hdir, hname) = blast_db_parts(human_db(), ["human_genome"])
        human = "_human-${hname}-${blast_db_date(hdir, hname)}-${blast_task()}"
    }
    def nonhuman = params.blast_nonhuman ? "" : "_no-nonhuman"
    return file(params.store_dir).toAbsolutePath().normalize().toString() +
        "/blast_cache/${db}_${blast_db_task()}_pid${blast_search_pident()}_max${params.blast_max_targets}${human}${nonhuman}"
}

def blast_cache_mount() {
    if (!params.blast_cache || !workflow.containerEngine)
        return ''
    def dir = blast_cache_root()
    return workflow.containerEngine in ['singularity', 'apptainer'] ? "-B ${dir}" : "-v ${dir}:${dir}"
}

def blast_db_exists(dir, name) {
    return ["${name}.nal", "${name}.nsq", "${name}.00.nsq"].any{ file("${dir}/${it}").exists() }
}

// [directory, database name] for a database option: a path without extensions (/db/blast/core_nt), or a directory
// holding a database named after it (/db/blast/core_nt/core_nt.*) or one of the default names
def blast_db_parts(path = params.blast_db, default_names = ["core_nt", "nt"]) {
    def db = file(path)
    if (!db.isDirectory())
        return [db.parent, db.name]
    def name = ([db.name] + default_names).find{ blast_db_exists(db, it) }
    if (name)
        return [db, name]
    // a directory beside a database of the same name (/db/blast/core_nt/ and /db/blast/core_nt.*)
    return [db.parent, db.name]
}

// Each search reads the whole database, so local chunks are large (5,000 nanopore reads took ~5 h per core_nt
// search). Small for a remote search, so NCBI is not sent one huge request.
def blast_chunk_reads() {
    return params.blast_chunk_reads ?: (params.blast_db ? 5000 : 20)
}

process pool_blast_queries {

    label "process_single"
    tag "all samples"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'
    containerOptions { blast_cache_mount() }

    input:
    // one "sample<TAB>label" line per file, in the order of the files
    val(manifest)
    path(queries, stageAs: "queries/query*")
    // <sample>.read_quals.tsv.gz of each sample (read_qualities), for the evaluation filter (blast_scope.py)
    path(read_quals, stageAs: "read_quals/*")
    // <sample>.<label>.strata.tsv of the labels that are only sampled by preset strata (Charon's uncalled reads,
    // uncalled.py strata), --blast_uncalled_per_stratum per stratum
    path(preset_strata, stageAs: "preset_strata/*")

    output:
    path("chunk_*.fasta"), emit: chunks, optional: true
    tuple path("map.tsv"), path("selected.tsv"), path("groups.tsv"), emit: tables
    path("published/blast_strata.tsv"), emit: strata
    path("published/*/*_blast_queries.fasta.gz"), emit: published

    script:
    cache = params.blast_cache ? blast_cache_root() : ""
    """
    cat > manifest.tsv <<'END_OF_MANIFEST'
${manifest.join('\n')}
END_OF_MANIFEST
    pool_blast_queries.py --manifest manifest.tsv --queries queries --cache "${cache}" --max_reads ${params.blast_max_reads ?: 0} --chunk_reads ${blast_chunk_reads()} \
      --read_quals read_quals --min_qual ${params.min_eval_qual} --min_length ${params.min_eval_length} \
      --per_stratum ${params.blast_filtered_per_stratum} --seed ${params.shuffle_seed} --skip_methods "${params.blast_skip_methods ?: ''}" \
      --preset_strata preset_strata --preset_per_stratum ${params.blast_uncalled_per_stratum}
    mv strata.tsv published/blast_strata.tsv
    """

    stub:
    // no chunks to search: one empty query file per sample and method, and the groups for split_blast_results
    """
    cat > groups.tsv <<'END_OF_MANIFEST'
${manifest.join('\n')}
END_OF_MANIFEST
    touch map.tsv selected.tsv
    mkdir -p published
    printf 'sample\\tmethod\\tstratum\\tn_reads\\tn_sampled\\n' > published/blast_strata.tsv
    while IFS=\$'\\t' read -r sample method; do
      mkdir -p "published/\$sample"
      printf '' | gzip > "published/\$sample/\${sample}_\${method}_blast_queries.fasta.gz"
    done < groups.tsv
    """
}

// A remote search can fail or hang, so it is retried with a growing wait and timeout. A chunk that still fails is
// written as "failed" lines rather than failing the task, so the summaries are always produced.
process blastn_chunk {

    label "process_medium_plus_mem"
    label "process_long"
    tag "${chunk.baseName}"
    container "ncbi/blast:2.16.0"

    input:
    path(chunk)
    path(blast_db_dir)
    val(blast_db_name)
    path(human_db_dir, stageAs: "human_db_dir")
    val(human_db_name)

    output:
    path("results_${chunk.baseName}.txt")

    script:
    out_name = "results_${chunk.baseName}.txt"
    remote = !params.blast_db
    threads = "-num_threads ${task.cpus}"
    dbopts = remote ? "-db nt -remote" : "-db ${blast_db_dir}/${blast_db_name} ${threads}"
    // qstart and qend last, so results cached before they were added (11 columns) still line up (evaluate.py)
    outfmt = '"6 qseqid sacc sscinames staxids sstart send evalue pident length bitscore qcovs qstart qend"'
    // A local search gets one attempt of up to 9 h, so the (up to two) searches end within the task's 30 h and a slow
    // chunk ends as "failed" lines; a remote one is retried with a growing timeout
    limit_secs = remote ? (params.blast_remote_timeout as nextflow.util.Duration).toSeconds() : 9 * 3600
    attempts = remote ? 5 : 1
    // the second search excludes human (9606) to find the best non-human hit, for leak tier 4
    search_opts = "-query ${chunk} -evalue 1e-6 -perc_identity ${blast_search_pident()} -max_target_seqs ${params.blast_max_targets} -outfmt ${outfmt}"
    blast_args = "${dbopts} -task ${blast_db_task()} ${search_opts}"
    search_all = "timeout \$((attempt * ${limit_secs})) blastn ${blast_args} -out all.tmp"
    search_nonhuman = "timeout \$((attempt * ${limit_secs})) blastn ${blast_args} -negative_taxids 9606 -out nonhuman.tmp"
    // with a human genome database (--blast_human_db, or human_genome beside --blast_db), the best human hit comes from
    // it (core_nt has no eukaryotic chromosomes, so its human hits are clones and short records)
    human_db = human_db() ? true : false
    search_human = human_db ? "timeout \$((attempt * ${limit_secs})) blastn -db ${human_db_dir}/${human_db_name} ${threads} -mt_mode 1 -task ${blast_task()} ${search_opts} -out human.tmp" : "true"
    // the unfiltered search is only needed for the human hits when there is no human database: with one, the human and
    // non-human searches give the best hit of each, and the unfiltered one would add a third pass over --blast_db
    run_all = !(human_db && params.blast_nonhuman)
    result_files = [run_all ? "all.txt" : null, params.blast_nonhuman ? "nonhuman.txt" : null, human_db ? "human.txt" : null].findAll().join(" ")
    done_check = result_files.split(" ").collect{ f -> "[ -e ${f} ]" }.join(" && ")
    wait_between = remote ? "sleep \$((attempt * 60))" : "true"
    """
    set -u
    # BLAST looks for taxonomy4blast.sqlite3 (needed by -negative_taxids) and taxdb (names) on BLASTDB, not beside -db
    ${remote ? "" : "export BLASTDB=\"\$PWD/${blast_db_dir}${human_db ? ":\$PWD/${human_db_dir}" : ""}\""}
    ${remote ? "sleep 5" : "true"}
    ok=0
    for attempt in \$(seq 1 ${attempts}); do
      # a search which finished (renamed from .tmp) is not run again on a later attempt
      ${run_all ? "[ -e all.txt ] || { ${search_all} && mv all.tmp all.txt; } || true" : "true"}
      ${params.blast_nonhuman ? "[ -e nonhuman.txt ] || { ${search_nonhuman} && mv nonhuman.tmp nonhuman.txt; } || true" : "true"}
      ${human_db ? "[ -e human.txt ] || { ${search_human} && mv human.tmp human.txt; } || true" : "true"}
      if ${done_check}; then ok=1; break; fi
      echo "BLAST attempt \$attempt failed" >&2
      ${wait_between}
    done
    : > result.tmp
    if [ "\$ok" = 1 ]; then
      for res in ${result_files}; do
        awk -v prefix="\${res%.txt}" '{ print prefix "\\t" \$0 }' "\$res" >> result.tmp
      done
    else
      grep '^>' ${chunk} | sed 's/^>//; s/[ \\t].*//' | awk '{ print "failed\\t" \$0 }' >> result.tmp || true
    fi
    mv result.tmp ${out_name}
    """

    stub:
    """
    touch results_${chunk.baseName}.txt
    """
}

process split_blast_results {

    label "process_single"
    tag "all samples"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'
    containerOptions { blast_cache_mount() }

    input:
    tuple path(map_file), path(selected), path(groups)
    path(results, stageAs: "results/*")

    output:
    path("out/*/blast/*.results_blastn.txt")

    script:
    cache = params.blast_cache ? blast_cache_root() : ""
    """
    mkdir -p results
    split_blast_results.py --map ${map_file} --selected ${selected} --groups ${groups} --results_dir results --cache "${cache}"
    """

    stub:
    """
    while IFS=\$'\\t' read -r sample method; do
      mkdir -p "out/\$sample/blast"
      touch "out/\$sample/blast/\${sample}.\${method}.results_blastn.txt"
    done < ${groups}
    """
}

workflow blast {
    take:
        query_ch    // [sample, label, fasta]
        read_quals_ch   // [sample, read_quals.tsv.gz]; may be empty
        preset_strata_ch    // <sample>.<label>.strata.tsv files of labels sampled by preset strata; may be empty

    main:
        if (params.blast_cache) {
            file(blast_cache_root()).mkdirs()
            log.info "BLAST cache: ${blast_cache_root()}"
        }
        // a remote search needs no database, but the input must be a file
        db = params.blast_db ? blast_db_parts() : [file("${projectDir}/assets/NO_FILE", checkIfExists: true), "nt"]
        def explicit_human = params.blast_human_db && params.blast_human_db != "none"
        if (explicit_human && !params.blast_db)
            error "--blast_human_db needs a local --blast_db for the other searches"
        // The human search is the default: without one, core_nt's human hits are only clones and short records
        if (params.blast_db && !params.blast_human_db && !human_db())
            error "No human_genome BLAST database beside --blast_db (${blast_db_parts()[0]}). Fetch it there (update_blastdb.pl --decompress human_genome), give its path with --blast_human_db, or run without it with --blast_human_db none"
        if (!params.blast_db && !params.blast_human_db)
            log.warn "Remote BLAST has no human genome database, so the best human hits come from nt (clones and short records)"
        if (human_db())
            log.info "Human BLAST database: ${human_db()}"
        human = human_db() ? blast_db_parts(human_db(), ["human_genome"]) : [file("${projectDir}/assets/NO_FILE", checkIfExists: true), "none"]
        if (human_db() && !blast_db_exists(human[0], human[1]))
            error "No BLAST database ${human[1]} in ${human[0]} (--blast_human_db ${params.blast_human_db}): give the database path without extensions"
        if (params.blast_db && !blast_db_exists(db[0], db[1]))
            error "No BLAST database ${db[1]} in ${db[0]} (--blast_db ${params.blast_db}): give the database path without extensions, e.g. /db/blast/core_nt for /db/blast/core_nt.*.nsq"
        // the non-human search (-negative_taxids) fails without taxonomy4blast.sqlite3, and names need taxdb, beside the database
        if (params.blast_db && params.blast_nonhuman && !file("${db[0]}/taxonomy4blast.sqlite3").exists())
            error "No taxonomy4blast.sqlite3 in ${db[0]}: the non-human BLAST search needs it beside the database (fetch it with update_blastdb.pl --decompress taxdb, or link it there), or set --blast_nonhuman false"
        if (params.blast_db && !file("${db[0]}/taxdb.btd").exists())
            log.warn "No taxdb.btd in ${db[0]}: BLAST hits will have no organism names (fetch taxdb with update_blastdb.pl --decompress taxdb)"

        query_ch
            .toList()
            .filter{ rows -> rows.size() > 0 }
            .multiMap{ rows ->
                manifest: rows.collect{ row -> "${row[0]}\t${row[1]}".toString() }
                files: rows.collect{ row -> row[2] }
            }
            .set{ pool_in }
        quals = read_quals_ch.map{ sample, f -> f }.collect().ifEmpty([])
        presets = preset_strata_ch.collect().ifEmpty([])
        pool_blast_queries(pool_in.manifest, pool_in.files, quals, presets)
        blastn_chunk(pool_blast_queries.out.chunks.flatten(), db[0], db[1], human[0], human[1])
        split_blast_results(pool_blast_queries.out.tables, blastn_chunk.out.collect().ifEmpty([]))
        split_blast_results.out
            .flatten()
            .map{ f ->
                def sample = f.parent.parent.name
                [sample, f.name.substring(sample.length() + 1).replaceFirst(/\.results_blastn\.txt$/, ''), f]
            }
            .set{ results }

    emit:
        results
}
