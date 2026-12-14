#!/usr/bin/env bash
# Replicate the Hall et al. runs: the artificial and simulated metagenomes, one run for nanopore and one for Illumina.
#   analysis/run_hall.sh <output directory> [extra nextflow options]
# The Charon indexes default to charon_big and charon_big_host_only, fetched by `charon fetch` from the Zenodo records
# below (pinned, so reruns use the same version). CHARON_DB_* override them with local uncompressed indexes, and REFS
# with a local copy of the reference. BLAST needs a local database: core_nt matches the web BLAST used to curate the
# truth sets.
# The truth check (each sample's truth table, the manifests' truth column) maps and BLASTs the reads with non-human
# truth that a method did not keep. The artificial samples use Hall's read2truth tables from Zenodo. The simulated ones
# have none there (their truth is in the read names): give a table as TRUTH_SIMULATED_ONT / TRUTH_SIMULATED_ILLUMINA
# (read_id<TAB>label, a path or URL), or a curated table for an artificial sample as TRUTH_ARTIFICIAL_ONT /
# TRUTH_ARTIFICIAL_ILLUMINA. The samplesheet the run used is written to <outdir>/<ont|illumina>/samplesheet.csv.
# The kept reads which map nowhere are not BLASTed (no tier 1a, --blast_unmapped false): in the Hall mixtures most of
# them are truly microbial, far too many to search, and the truth tables say which reads are human.
# Eager cleanup is off and -resume is on, so a rerun reuses every unchanged task (the Hall data is small enough to
# keep the work directory).
# Each run has its own --slot_dir, so it does not clash with another pipeline run started from the same directory.
set -euo pipefail

ONT_RECORD=${ONT_RECORD:-24559698}             # 10.5281/zenodo.24559698
ILLUMINA_RECORD=${ILLUMINA_RECORD:-24531993}   # 10.5281/zenodo.24531993
CHARON_DB_ONT=${CHARON_DB_ONT:-}
CHARON_DB_ILLUMINA=${CHARON_DB_ILLUMINA:-}
CHARON_DB_HOST_ONLY_ONT=${CHARON_DB_HOST_ONLY_ONT:-}
CHARON_DB_HOST_ONLY_ILLUMINA=${CHARON_DB_HOST_ONLY_ILLUMINA:-}
BLAST_HUMAN_DB=${BLAST_HUMAN_DB:-}   # human BLAST database for the best human hit; unset: human_genome beside BLAST_DB
READ_TYPES=${READ_TYPES:-ont illumina}   # which runs, in order: ont, illumina or both
REFS=${REFS:-}   # a local copy of T2T_ref_plus_EBV_fungi_mycoplasma.fa.gz; unset: downloaded from Zenodo once
BLAST_DB=${BLAST_DB:?set to the BLAST database path without extensions, e.g. /db/blast/core_nt}
STORE_DIR=${STORE_DIR:-$PWD/store_dir}
PROFILE=${PROFILE:-docker}
TRUTH_ARTIFICIAL_ONT=${TRUTH_ARTIFICIAL_ONT:-}             # unset: the manifest's (Zenodo read2truth.ont.tsv)
TRUTH_SIMULATED_ONT=${TRUTH_SIMULATED_ONT:-}               # unset: no truth check for simulated_ont
TRUTH_ARTIFICIAL_ILLUMINA=${TRUTH_ARTIFICIAL_ILLUMINA:-}   # unset: the manifest's (Zenodo read2truth.illumina.tsv)
TRUTH_SIMULATED_ILLUMINA=${TRUTH_SIMULATED_ILLUMINA:-}     # unset: no truth check for simulated_illumina

outdir=${1:?usage: $0 <output directory> [nextflow options]}
shift
mkdir -p "$outdir" && outdir=$(cd "$outdir" && pwd)  # absolute, as the slot dir is used from task directories
pipeline=$(cd "$(dirname "$0")/.." && pwd)

run() {
    local name=$1 manifest=$2 record=$3 db=$4 db_host_only=$5 read_type=$6 truth_artificial=$7 truth_simulated=$8
    shift 8
    local opts=(--charon_index_record "$record")
    [[ -n $db ]] && opts+=(--db "$db")
    [[ -n $db_host_only ]] && opts+=(--db_host_only "$db_host_only")
    [[ -n $REFS ]] && opts+=(--refs "$REFS")
    [[ -n $BLAST_HUMAN_DB ]] && opts+=(--blast_human_db "$BLAST_HUMAN_DB")
    mkdir -p "$outdir/$name"
    # the manifest with any truth table given above in its truth column
    local samplesheet="$outdir/$name/samplesheet.csv"
    awk -F, -v OFS=, -v art="$truth_artificial" -v sim="$truth_simulated" '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == "truth") col = i; print; next }
        $1 ~ /^artificial_/ && art != "" { $col = art }
        $1 ~ /^simulated_/ && sim != "" { $col = sim }
        { print }' "$pipeline/manifests/$manifest" > "$samplesheet"
    awk -F, 'NR > 1 && $NF == "" { print "No truth table for " $1 ": no truth check for it" > "/dev/stderr" }' "$samplesheet"
    nextflow run "$pipeline/main.nf" -profile "$PROFILE" \
        --input "$samplesheet" \
        "${opts[@]}" --read_type "$read_type" \
        --charon true --charon_host_only true --deacon true --deacon_sensitive true --nohuman true \
        --evaluate_host true --evaluate_microbial true --keep_downloads true --kept_complexity false \
        --blast_db "$BLAST_DB" --store_dir "$STORE_DIR" \
        --outdir "$outdir/$name" --slot_dir "$outdir/$name/.charon_slots" \
        --eager_cleanup false -resume -ansi-log false "$@" &> "$outdir/$name/nextflow.log"
}

for read_type in $READ_TYPES; do
    case $read_type in
        ont) run ont hall_ont.csv "$ONT_RECORD" "$CHARON_DB_ONT" "$CHARON_DB_HOST_ONLY_ONT" ont \
               "$TRUTH_ARTIFICIAL_ONT" "$TRUTH_SIMULATED_ONT" "$@" ;;
        illumina) run illumina hall_illumina.csv "$ILLUMINA_RECORD" "$CHARON_DB_ILLUMINA" "$CHARON_DB_HOST_ONLY_ILLUMINA" illumina \
                    "$TRUTH_ARTIFICIAL_ILLUMINA" "$TRUTH_SIMULATED_ILLUMINA" "$@" ;;
        *) echo "READ_TYPES: unknown read type $read_type (use ont and/or illumina)" >&2; exit 1 ;;
    esac
done
