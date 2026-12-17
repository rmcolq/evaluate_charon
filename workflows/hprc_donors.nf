// HPRC donor analysis (--hprc_donors, or --donor_assemblies): for samples sequenced from HPRC donors, how much of
// their own donor's genome the reads each method kept carry, and the donors' variants with population allele
// frequencies for analysis/identifying_content.py. Everything here is specific to such samples; it runs after the
// general evaluation (modules/evaluate_dehosting.nf) and uses its candidate reads, mapping index and read qualities.
//   donor assemblies    <store_dir>/hprc_assemblies/<sample>/               --donor_assembly_index, or --donor_assemblies
//   donor sites         <outdir>/<sample>/<sample>_donor_sites               (with --evaluate_microbial)
//   HPRC CHM13 VCF      <store_dir>/hprc_vcf/ (2.5 GB, once)                 --hprc_vcf
//   donor SNVs          <store_dir>/donor_variants/<vcf>/<sample>/
//   allele frequencies  <store_dir>/allele_freq/<source>/ and, per donor,
//                       <store_dir>/donor_variants/<vcf>/<sample>/<source>[_<tag>][_<hash>]/ --af_source, --af_vcfs
//   per-donor tables    <outdir>/donor_variants/<sample>.tsv.gz

include { resolve_path } from '../modules/utils'
include { download as download_assembly; download as download_vcf; download as download_af; url_name; is_url; recorded_md5; warn_unrecorded } from '../modules/fetch'
include { donor_reads; donor_align; donor_sites_table; donor_snvs; donor_af; publish_donor_variants; af_source_files; af_store_label } from '../modules/hprc_donors'

// [sample, hap1, hap2] of the run's samples listed in --donor_assembly_index (sample_id, haplotype 1/2, assembly URL,
// assembly_md5: a digest or a checksum-file URL), each assembly downloaded once into <store_dir>/hprc_assemblies/
workflow donor_assembly_downloads {
    take:
    ids     // the run's sample ids (a list)

    main:
    rows = channel.fromPath(resolve_path(params.donor_assembly_index.toString()), checkIfExists: true)
        .splitCsv(header: true)
        .filter{ row -> row.sample_id in ids && row.haplotype.toString() in ["1", "2"] }
    download_assembly(rows.map{ row -> [[row.sample_id, row.haplotype.toString()], "hprc_assemblies/${row.sample_id}",
                                        row.assembly, row.assembly_md5 ?: "", url_name(row.assembly)] })
    donors = download_assembly.out
        .map{ key, f -> [key[0], [(key[1]): f]] }
        .groupTuple(size: 2)
        .map{ id, maps -> def m = maps.inject([:]){ acc, x -> acc + x }; [id, m["1"], m["2"]] }

    emit:
    donors
}

// <outdir>/donor_variants/<sample>.tsv.gz for each donor: its SNVs from --hprc_vcf, with allele frequencies from
// --af_source unless that is "none"
workflow donor_variant_tables {
    take:
    donor_ids   // channel of sample ids

    main:
    def vcf = params.hprc_vcf.toString()
    def vcf_tag = url_name(vcf).replaceAll(/\.vcf\.gz$|\.bcf$/, '')
    // the VCF and its index: downloaded once into <store_dir>/hprc_vcf/ (no md5 is published: checked against the md5s
    // recorded in resources/download_md5s.tsv), or a local copy
    if (is_url(vcf)) {
        def name = url_name(vcf)
        def tbi = "${name}.tbi".toString()
        def files = [[name, vcf, recorded_md5(name)], [tbi, "${vcf}.tbi".toString(), recorded_md5(tbi)]]
        warn_unrecorded("--hprc_vcf", files, "hprc_vcf")
        download_vcf(channel.fromList(files.collect{ n, url, md5 -> [n, "hprc_vcf", url, md5, n] }))
        vcf_files = download_vcf.out.map{ _key, f -> f }.toSortedList{ a, b -> a.name <=> b.name }
    } else {
        def local = file(resolve_path(vcf), type: "file", checkIfExists: true)
        vcf_files = channel.value([local] + [file("${local}.tbi"), file("${local}.csi")].findAll{ f -> f.exists() })
    }
    donor_snvs(donor_ids.combine(vcf_files.map{ files -> [files] }).map{ id, files -> [id, vcf_tag, files[0].name, files] })

    if (params.af_source == "none") {
        annotated = donor_snvs.out
    } else {
        if (params.af_vcfs) {
            af_files = channel.fromPath(params.af_vcfs.toString(), checkIfExists: true)
                .flatMap{ f -> [f] + [file("${f}.tbi"), file("${f}.csi")].findAll{ i -> i.exists() } }
                .toList()
        } else {
            def files = af_source_files(params.af_source.toString())
            warn_unrecorded("--af_source ${params.af_source}", files, "allele_freq/${params.af_source}")
            download_af(channel.fromList(files.collect{ name, url, md5 ->
                [name, "allele_freq/${params.af_source}", url, md5, name] }))
            af_files = download_af.out.map{ _key, f -> f }.toList()
        }
        donor_af(donor_snvs.out.map{ id, snvs -> [id, vcf_tag, snvs] }, af_files, params.af_source, af_store_label())
        annotated = donor_af.out.table
    }
    publish_donor_variants(annotated)

    emit:
    tables = publish_donor_variants.out
}

// The HPRC donor analysis of the run's samples that have donor assemblies
workflow hprc_donors {
    take:
    ids             // the run's sample ids (a list)
    candidates      // [id, method, reads]: each method's investigated kept reads (evaluate_dehosting; empty without
                    // --evaluate_microbial)
    refs            // the T2T mapping index
    read_quals      // [id, read qualities]

    main:
    def ref_bed = file(resolve_path(params.ref_bed), type: "file", checkIfExists: true)
    // each donor's two haplotype assemblies: --donor_assemblies (sample_id,hap1,hap2), or downloaded from
    // --donor_assembly_index; samples not listed are skipped
    if (params.donor_assemblies) {
        donor_ch = channel.fromPath(resolve_path(params.donor_assemblies.toString()), checkIfExists: true)
            .splitCsv(header: true)
            .filter{ row -> row.sample_id in ids }
            .map{ row -> [row.sample_id, file(resolve_path(row.hap1), type: "file", checkIfExists: true),
                          file(resolve_path(row.hap2), type: "file", checkIfExists: true)] }
    } else {
        donor_assembly_downloads(ids)
        donor_ch = donor_assembly_downloads.out.donors
        // the CSV the run used, for --donor_assemblies in later runs or elsewhere
        donor_ch.map{ id, hap1, hap2 -> "${id},${hap1},${hap2}" }
            .collectFile(name: "donor_assemblies.csv", storeDir: params.outdir, seed: "sample_id,hap1,hap2", newLine: true, sort: true)
    }

    // Donor-distinguishing sites: the kept reads investigated (every method's BLAST candidates) aligned to T2T and to
    // each of the donor's haplotypes
    donor_reads(candidates.map{ id, _method, f -> [id, f] }.groupTuple().join(donor_ch.map{ row -> [row[0]] }))
    def targets = donor_ch.map{ id, hap1, hap2 -> [[id, "hap1", hap1], [id, "hap2", hap2]] }.flatMap{ rows -> rows }
        .mix(donor_ch.combine(refs).map{ row -> [row[0], "t2t", row[3]] })
    donor_align(donor_reads.out.map{ id, reads, _kept_by -> [id, reads] }.combine(targets, by: 0))
    donor_align.out
        .map{ id, target, sam -> [id, [(target): sam]] }
        .groupTuple(size: 3)
        .map{ id, maps -> [id, maps.inject([:]){ acc, m -> acc + m }] }
        .join(donor_reads.out.map{ id, _reads, kept_by -> [id, kept_by] })
        .join(read_quals)
        .map{ id, sams, kept_by, quals -> [id, kept_by, sams.t2t, sams.hap1, sams.hap2, quals] }
        .set{ donor_in }
    donor_sites_table(donor_in, ref_bed)

    // each donor's SNVs and their allele frequencies, for analysis/identifying_content.py
    if (params.hprc_vcf) {
        donor_variant_tables(donor_ch.map{ row -> row[0] })
    }
}
