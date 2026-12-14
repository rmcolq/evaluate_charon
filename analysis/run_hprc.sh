#!/usr/bin/env bash
# Run the HPRC human samples: nanopore BAMs and Illumina CRAMs of read pairs, public on S3 (manifests/human_*.csv).
#   analysis/run_hprc.sh <output directory> [extra nextflow options]
# Every method, with host and microbial evaluation and BLAST against a local core_nt plus the human genome database
# (human_genome beside BLAST_DB unless BLAST_HUMAN_DB is set). Every read is human, so what each method keeps is a leak
# apart from real non-human sequence (EBV: the cell lines are EBV-transformed).
# The paper analyses are on: nohuman with HPRC release 2 as well (nohuman_r2, the donor-in-index test), the T2T
# annotation class of each read (--annotation) and the HPRC donor analysis (--hprc_donors: donor assemblies, the HPRC
# VCF and 1000 Genomes allele frequencies, ~64 GB downloaded once into STORE_DIR). Extra options come last, so e.g.
# --hprc_donors false turns one off.
# The Charon indexes default to charon_big and charon_big_host_only, fetched by `charon fetch` from the Zenodo records
# below (pinned, so reruns use the same version). CHARON_DB_* override them with local uncompressed indexes, and REFS
# with a local copy of the reference. The Illumina CRAMs need the reference they were aligned to (CRAM_REF).
# The inputs are large, so eager cleanup stays on and MAX_SAMPLES samples are in flight at once (disk use; the per-step
# task limits follow it, and memory decides what starts); -resume reuses the tasks which were not cleaned up.
# The kept reads which map nowhere are BLASTed too (tier 1a, --blast_unmapped): in human samples few kept reads are truly
# microbial, so this is affordable. BLAST_UNMAPPED=false turns it off.
# Each run has its own --slot_dir, so it does not clash with another pipeline run started from the same directory.
set -euo pipefail

ONT_RECORD=${ONT_RECORD:-24559698}             # 10.5281/zenodo.24559698
ILLUMINA_RECORD=${ILLUMINA_RECORD:-24531993}   # 10.5281/zenodo.24531993
CHARON_DB_ONT=${CHARON_DB_ONT:-}
CHARON_DB_ILLUMINA=${CHARON_DB_ILLUMINA:-}
CHARON_DB_HOST_ONLY_ONT=${CHARON_DB_HOST_ONLY_ONT:-}
CHARON_DB_HOST_ONLY_ILLUMINA=${CHARON_DB_HOST_ONLY_ILLUMINA:-}
ONT_MANIFEST=${ONT_MANIFEST:-human_nanopore.csv}   # or human_nanopore_mini.csv (10 samples)
ILLUMINA_MANIFEST=${ILLUMINA_MANIFEST:-human_illumina_paired.csv}
CRAM_REF=${CRAM_REF:-}   # GRCh38_full_analysis_set_plus_decoy_hla.fa, needed for the Illumina CRAMs
BLAST_HUMAN_DB=${BLAST_HUMAN_DB:-}   # human BLAST database for the best human hit; unset: human_genome beside BLAST_DB
BLAST_UNMAPPED=${BLAST_UNMAPPED:-true}
MAX_SAMPLES=${MAX_SAMPLES:-1}
READ_TYPES=${READ_TYPES:-ont illumina}   # which runs, in order: ont, illumina or both
REFS=${REFS:-}   # a local copy of T2T_ref_plus_EBV_fungi_mycoplasma.fa.gz; unset: downloaded from Zenodo once
BLAST_DB=${BLAST_DB:?set to the BLAST database path without extensions, e.g. /db/blast/core_nt}
STORE_DIR=${STORE_DIR:-$PWD/store_dir}
PROFILE=${PROFILE:-docker}

outdir=${1:?usage: $0 <output directory> [nextflow options]}
shift
mkdir -p "$outdir" && outdir=$(cd "$outdir" && pwd)  # absolute, as the slot dir is used from task directories
pipeline=$(cd "$(dirname "$0")/.." && pwd)

run() {
    local name=$1 manifest=$2 record=$3 db=$4 db_host_only=$5 read_type=$6
    shift 6
    local opts=(--charon_index_record "$record")
    [[ -n $db ]] && opts+=(--db "$db")
    [[ -n $db_host_only ]] && opts+=(--db_host_only "$db_host_only")
    [[ -n $REFS ]] && opts+=(--refs "$REFS")
    [[ -n $BLAST_HUMAN_DB ]] && opts+=(--blast_human_db "$BLAST_HUMAN_DB")
    [[ $read_type == illumina ]] && opts+=(--cram_ref "${CRAM_REF:?set CRAM_REF to the reference the Illumina CRAMs were aligned to}")
    mkdir -p "$outdir/$name"
    nextflow run "$pipeline/main.nf" -profile "$PROFILE" \
        --input "$pipeline/manifests/$manifest" --s3_anonymous true \
        "${opts[@]}" --read_type "$read_type" \
        --charon true --charon_host_only true --deacon true --deacon_sensitive true --nohuman true --nohuman_r2 true \
        --annotation true --hprc_donors true \
        --evaluate_host true --evaluate_microbial true --blast_unmapped "$BLAST_UNMAPPED" \
        --blast_db "$BLAST_DB" --store_dir "$STORE_DIR" --max_concurrent_samples "$MAX_SAMPLES" \
        --outdir "$outdir/$name" --slot_dir "$outdir/$name/.charon_slots" \
        -resume -ansi-log false "$@" &> "$outdir/$name/nextflow.log"
}

for read_type in $READ_TYPES; do
    case $read_type in
        ont) run ont "$ONT_MANIFEST" "$ONT_RECORD" "$CHARON_DB_ONT" "$CHARON_DB_HOST_ONLY_ONT" ont "$@" ;;
        illumina) run illumina "$ILLUMINA_MANIFEST" "$ILLUMINA_RECORD" "$CHARON_DB_ILLUMINA" "$CHARON_DB_HOST_ONLY_ILLUMINA" illumina "$@" ;;
        *) echo "READ_TYPES: unknown read type $read_type (use ont and/or illumina)" >&2; exit 1 ;;
    esac
done
