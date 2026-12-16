// Processes of the HPRC donor analysis (workflows/hprc_donors.nf, --hprc_donors): donor-distinguishing sites of the
// kept reads against each sample's own donor assemblies, and the donors' SNVs with population allele frequencies.
// Specific to samples whose donors have HPRC assemblies and genotypes; the rest of the pipeline is general.

include { minimap2_preset } from './utils'
include { url_name; recorded_md5 } from './fetch'

// The kept reads of a sample investigated for donor-distinguishing sites (the BLAST candidates of every method: a human
// alignment, or none with --blast_unmapped), each once, and which methods kept each (read<TAB>method)
process donor_reads {

    label "process_single"
    tag "${unique_id}"
    container "community.wave.seqera.io/library/samtools:1.21--1929a413d00e1d7a"

    input:
    tuple val(unique_id), path(queries, stageAs: "queries/*")

    output:
    tuple val(unique_id), path("${unique_id}.donor_reads.fasta"), path("${unique_id}.kept_by.tsv")

    script:
    // the query files are named <sample>.<method>.query.fasta (extract_microbial_host_hits)
    """
    : > ${unique_id}.kept_by.tsv
    for f in queries/*; do
      method=\$(basename "\$f" .query.fasta)
      method=\${method#${unique_id}.}
      grep '^>' "\$f" | sed 's/^>//; s/[ \\t].*//' | awk -v m="\$method" '{print \$0 "\\t" m}' >> ${unique_id}.kept_by.tsv || true
    done
    cat queries/* | awk '/^>/ {name=\$1; keep=!(name in seen); seen[name]} keep' > ${unique_id}.donor_reads.fasta
    """

    stub:
    """
    touch ${unique_id}.donor_reads.fasta ${unique_id}.kept_by.tsv
    """
}

// The reads aligned (primary only, --cs) to one target: T2T (the mapping index) or a donor haplotype
process donor_align {

    label "process_medium"
    tag "${unique_id} ${target_name}"
    container "community.wave.seqera.io/library/minimap2:2.28--78db3d0b6e5cb797"

    input:
    tuple val(unique_id), path(reads), val(target_name), path(target)

    output:
    tuple val(unique_id), val(target_name), path("${unique_id}.${target_name}.donor.sam")

    script:
    """
    minimap2 -ax ${minimap2_preset()} --cs --secondary=no -t ${task.cpus} ${target} ${reads} --sam-hit-only > ${unique_id}.${target_name}.donor.sam
    """

    stub:
    """
    printf '@HD\\tVN:1.6\\n' > ${unique_id}.${target_name}.donor.sam
    """
}

// <sample>_donor_sites: donor-distinguishing sites of each read against T2T
process donor_sites_table {

    label "process_low"
    tag "${unique_id}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(unique_id), path(kept_by), path(t2t_sam), path(hap1_sam), path(hap2_sam), path(read_quals)
    path(ref_bed)

    output:
    path "${unique_id}_donor_sites.*"

    script:
    """
    donor_sites.py --sample ${unique_id} --t2t_sam ${t2t_sam} --hap1_sam ${hap1_sam} --hap2_sam ${hap2_sam} --kept_by ${kept_by} \
      --read_quals ${read_quals} --ref_bed ${ref_bed} \
      --min_eval_qual ${params.min_eval_qual} --min_eval_length ${params.min_eval_length} --out ${unique_id}_donor_sites
    """

    stub:
    """
    printf 'read_id\\n' | gzip > ${unique_id}_donor_sites.csv.gz
    """
}

// 1000 Genomes on CHM13v2.0, 2504 unrelated samples, per-superpopulation counts (no md5 published: checked against the
// md5s recorded in resources/download_md5s.tsv)
def kg_url() {
    return 'https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/unrelated_samples_2504/allele_freq'
}

def kg_populations() {
    return ['AFR', 'AMR', 'EAS', 'EUR', 'SAS']
}

// gnomAD v3.1.2 lifted to CHM13 (Ensembl rapid release 2022_10); md5s from that folder's md5sum.txt
def gnomad_files() {
    def url = 'https://ftp.ensembl.org/pub/rapid-release/species/Homo_sapiens/GCA_009914755.4/ensembl/variation/2022_10/vcf/Homo_sapiens-GCA_009914755.4-2022_10-gnomad.vcf.gz'
    return [[url_name(url), url, '3ef85560a1ec4d5bc5d84bbf12ba01e2'],
            ["${url_name(url)}.tbi".toString(), "${url}.tbi".toString(), '50330a1cac06dd2c6073b8d95487483e']]
}

// The folder donor_af stores a donor's frequencies under: --af_source, plus --af_tag where it is read (not 1000g) and
// a short hash of the --af_vcfs glob when given, so that another tag or other files are not served old tables. The
// default (1000g, downloaded) keeps the plain name "1000g".
def af_store_label() {
    def label = params.af_source.toString()
    if (label != "1000g")
        label += "_${params.af_tag}"
    if (params.af_vcfs)
        label += "_${params.af_vcfs.toString().md5().take(8)}"
    return label
}

// [name, url, md5] of the frequency VCFs (and indexes) of --af_source
def af_source_files(String source) {
    if (source == "1000g") {
        return ((1..22).collect{ c -> "chr${c}" } + ["chrX", "chrY"]).collectMany{ c ->
            def name = "1KGP.CHM13v2.0.${c}.recalibrated.snp_indel.pass.withafinfo.vcf.gz"
            def tbi = "${name}.tbi".toString()
            [[name, "${kg_url()}/${name}".toString(), recorded_md5(name)], [tbi, "${kg_url()}/${tbi}".toString(), recorded_md5(tbi)]]
        }
    }
    if (source == "gnomad") {
        return gnomad_files()
    }
    error("--af_source must be 1000g, gnomad or none (got ${source})")
}

// awk functions: a CHM13 contig name in one form, chr1..chr22, chrX, chrY, chrM (as analysis/identifying_content.py
// contig()): RefSeq and GenBank accessions, PanSN (CHM13#0#chr1), CHM13.chr1 and bare names (1, MT)
def norm_awk() {
    return '''
function init_norm(   i) {
    for (i = 1; i <= 22; i++) { acc["NC_0609" (24 + i) ".1"] = "chr" i; acc["CP0682" (78 - i) ".2"] = "chr" i }
    acc["NC_060947.1"] = "chrX"; acc["CP068255.2"] = "chrX"; acc["NC_060948.1"] = "chrY"; acc["CP086569.2"] = "chrY"
    acc["CP068254.1"] = "chrM"
}
function norm(c) {
    sub(/^.*#/, "", c); sub(/^(CHM13|chm13)[.]/, "", c)
    if (c in acc) return acc[c]
    if (c ~ /^([0-9]+|X|Y|M|MT)$/) c = "chr" c
    if (c == "chrMT") c = "chrM"
    return c
}
'''
}

// A donor's SNVs from the HPRC CHM13 graph VCF (downloaded once, or a local copy), for that one sample:
// chrom (chr1 form), pos, ref, alt, gt; one alternative allele per row. Alleles the donor lacks are trimmed (-a),
// multiallelic records split, and only SNVs kept; a GT with a missing haplotype (.|1) is kept.
process donor_snvs {
    label "process_low"
    tag "${donor}"
    storeDir { "${params.store_dir}/donor_variants/${vcf_tag}/${donor}" }
    container 'quay.io/biocontainers/bcftools:1.22--h3a4d415_1'

    input:
    tuple val(donor), val(vcf_tag), val(source), path(vcf_files)

    output:
    tuple val(donor), path("${donor}.snvs.tsv.gz")

    script:
    """
    set -o pipefail
    bcftools query -l '${source}' > samples.txt
    grep -qx '${donor}' samples.txt || { echo "${donor} is not a sample of ${source}" >&2; exit 1; }
    # the read is checked (check_vcf_query.sh): bcftools can die partway through a file, print a read error and
    # still exit 0, and a short SNV table would then be taken for a donor with few variants
    rc=0
    { bcftools view -s '${donor}' -a -Ou '${source}' \\
      | bcftools norm -m -any -Ou \\
      | bcftools view -v snps -Ou \\
      | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\n' \\
      | awk -F '\\t' -v OFS='\\t' '${norm_awk()} BEGIN { init_norm() } { \$1 = norm(\$1); print }' > snvs.tsv ; } 2> query.err || rc=\$?
    cat query.err >&2 || true
    check_vcf_query.sh --file '${source}' --result snvs.tsv --stderr query.err --status "\$rc" --min-rows 1
    gzip -c snvs.tsv > ${donor}.snvs.tsv.gz
    """

    stub:
    """
    printf 'chr1\\t10\\tA\\tG\\t0|1\\n' | gzip > ${donor}.snvs.tsv.gz
    """
}

// The donor's SNVs with a population allele frequency (6th column; "." where the source has none), read from the
// frequency VCFs at the donor's positions only: <donor>.tsv.gz for analysis/identifying_content.py. Stored under
// store_label (af_store_label: the source, and the tag and the --af_vcfs glob where they decide the frequencies)
process donor_af {
    label "process_low"
    tag "${donor} ${af_source}"
    storeDir { "${params.store_dir}/donor_variants/${vcf_tag}/${donor}/${store_label}" }
    container 'quay.io/biocontainers/bcftools:1.22--h3a4d415_1'

    input:
    tuple val(donor), val(vcf_tag), path(snvs, stageAs: 'snvs.tsv.gz')
    path(af_vcfs, stageAs: 'af/*')
    val(af_source)
    val(store_label)

    output:
    tuple val(donor), path("${donor}.tsv.gz"), emit: table
    tuple val(donor), path("${donor}.af_query_counts.tsv"), emit: counts

    script:
    def attempts = 3
    def fmt = af_source == '1000g'
        ? '%CHROM\\t%POS\\t%REF\\t%ALT' + kg_populations().collect{ p -> "\\t%INFO/AC_${p}_unrel\\t%INFO/AN_${p}_unrel" }.join('') + '\\n'
        : "%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/${params.af_tag}\\n"
    // the INFO tags read (only these are kept, so tags the file uses but does not define in its header, such as
    // 1000g's AC_Hom_*/AC_Het_*, do not stop bcftools)
    def keep = af_source == '1000g'
        ? '^A[CN]_(' + kg_populations().join('|') + ')_unrel\$'
        : "^${params.af_tag}\$"
    // 1000g: AF = summed AC / summed AN over the superpopulations; otherwise the tag as it is
    def af_expr = af_source == '1000g'
        ? 'ac = 0; an = 0; for (i = 5; i < NF; i += 2) { if ($i != ".") ac += $i; if ($(i + 1) != ".") an += $(i + 1) }; af = an > 0 ? ac / an : "."'
        : 'af = $5'
    """
    set -o pipefail
    ls af | grep -E '[.](vcf[.]gz|bcf)\$' | sed 's|^|af/|' > vcfs.txt
    while read -r f; do tabix -l "\$f"; done < vcfs.txt | sort -u > contigs.txt
    # the donor's positions, under the frequency VCFs' own contig names
    gzip -cd snvs.tsv.gz | awk -F '\\t' -v OFS='\\t' '${norm_awk()}
        BEGIN { init_norm() } NR == FNR { name[norm(\$1)] = \$1; next } (\$1 in name) { print name[\$1], \$2 }' \\
        contigs.txt - | sort -k1,1 -k2,2n -u > regions.tsv
    : > af.tsv
    : > af_raw.tsv
    printf 'file\\tcontigs_queried\\tregions_requested\\tpositions_returned\\tmin_span\\tattempt\\tstatus\\treason\\n' > ${donor}.af_query_counts.tsv
    if [ -s regions.tsv ]; then
        # Records are read as text (tabix) and cut to the 8 site columns and the INFO tags read: the 1000g files
        # list 2504 samples in the header but carry no genotype columns, and use INFO tags they do not define, and
        # bcftools refuses both (including with -G, as subsetting samples then fails on the undefined tags).
        # Each file is queried on its own and checked (check_vcf_query.sh) against the regions it was asked about: a
        # read can die partway through a file, print a read error and still exit 0, and a short result is then
        # indistinguishable from "these positions have no frequency" (and would be cached by storeDir). Failures
        # looked transient, so a query is retried up to ${attempts} times before the task fails.
        while read -r f; do
            tabix -l "\$f" > file_contigs.txt
            attempt=1
            while : ; do
                rc=0
                { tabix -h -R regions.tsv "\$f" \\
                  | awk -F '\\t' -v OFS='\\t' -v keep='${keep}' '/^##/ { print; next }
                      /^#CHROM/ { print \$1, \$2, \$3, \$4, \$5, \$6, \$7, \$8; next }
                      { n = split(\$8, kv, ";"); info = ""
                        for (i = 1; i <= n; i++) { split(kv[i], p, "="); if (p[1] ~ keep) info = info (info == "" ? "" : ";") kv[i] }
                        print \$1, \$2, \$3, \$4, \$5, \$6, \$7, (info == "" ? "." : info) }' \\
                  | bcftools view -v snps -Ou | bcftools norm -m -any -Ou | bcftools query -f '${fmt}' > part.tsv ; } 2> query.err || rc=\$?
                if check_vcf_query.sh --file "\$(basename "\$f")" --regions regions.tsv --contigs file_contigs.txt \\
                       --result part.tsv --stderr query.err --status "\$rc" --min-span '${params.af_min_span}' \\
                       --attempt "\$attempt" --counts ${donor}.af_query_counts.tsv; then
                    break
                fi
                cat query.err >&2 || true
                if [ "\$attempt" -ge ${attempts} ]; then
                    echo "donor_af: giving up on \$f after ${attempts} attempt(s); see ${donor}.af_query_counts.tsv" >&2
                    exit 1
                fi
                echo "donor_af: retrying \$f (attempt \$((attempt + 1)) of ${attempts})" >&2
                attempt=\$((attempt + 1))
                sleep 10
            done
            cat part.tsv >> af_raw.tsv
        done < vcfs.txt
        awk -F '\\t' -v OFS='\\t' '${norm_awk()} BEGIN { init_norm() } { ${af_expr}; print norm(\$1), \$2, \$3, \$4, af }' af_raw.tsv > af.tsv
    fi
    gzip -cd snvs.tsv.gz | awk -F '\\t' -v OFS='\\t' 'FILENAME == "af.tsv" { af[\$1 ":" \$2 ":" \$3 ":" \$4] = \$5; next }
        { k = \$1 ":" \$2 ":" \$3 ":" \$4; print \$0, (k in af ? af[k] : ".") }' af.tsv - | gzip > ${donor}.tsv.gz
    """

    stub:
    """
    printf 'chr1\\t10\\tA\\tG\\t0|1\\t0.001\\n' | gzip > ${donor}.tsv.gz
    printf 'file\\tcontigs_queried\\tregions_requested\\tpositions_returned\\tmin_span\\tattempt\\tstatus\\treason\\n' > ${donor}.af_query_counts.tsv
    """
}

// Copies each donor's table out of the store into <outdir>/donor_variants/<sample>.tsv.gz (a storeDir task that a
// later run skips publishes nothing, so this small task always runs)
process publish_donor_variants {
    label "process_single"
    tag "${donor}"
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'

    input:
    tuple val(donor), path(table, stageAs: 'in/*')

    output:
    path "${donor}.tsv.gz"

    script:
    """
    cp -L ${table} ${donor}.tsv.gz
    """
}
