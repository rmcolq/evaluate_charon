// Reference inputs any dataset mapped to T2T can use, fetched by the pipeline the first time they are needed and
// kept in --store_dir (storeDir: a later run with the same --store_dir skips the task); a local path is used as it is.
// A failed download fails its task (no file is stored); -resume retries it.
//   T2T annotation      <store_dir>/t2t_annotation/      --annotation (--annotation_repeatmasker, --annotation_censat)
// Inputs of one dataset's own analysis are in that dataset's workflow (HPRC donors: workflows/hprc_donors.nf).

include { resolve_path } from './utils'
include { download as download_annotation; url_name; is_url } from './fetch'

// The T2T annotation files, downloaded once (URL) or used as given (path): [repeatmasker, censat], NO_FILE if unset
workflow annotation_inputs {
    main:
    def no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)
    def wanted = [["repeatmasker", params.annotation_repeatmasker], ["censat", params.annotation_censat]]
    def urls = wanted.findAll{ row -> row[1] && is_url(row[1]) }
    def local = wanted.findAll{ row -> !(row[1] && is_url(row[1])) }
        .collect{ row -> [row[0], row[1] ? file(resolve_path(row[1].toString()), type: "file", checkIfExists: true) : no_file] }
    download_annotation(channel.fromList(urls.collect{ row ->
        [row[0], "t2t_annotation", row[1].toString(), "", url_name(row[1].toString())] }))
    files = download_annotation.out.mix(channel.fromList(local)).toList()
        .map{ rows -> def m = rows.collectEntries{ row -> [(row[0]): row[1]] }; [m.repeatmasker, m.censat] }

    emit:
    files
}
