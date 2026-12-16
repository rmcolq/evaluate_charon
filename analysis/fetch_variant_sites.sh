#!/bin/bash
# Fetch 1000G (CHM13v2.0, 2504 unrelated) allele frequencies over the regions a run's residue
# covers, for Figure 4's counted-sites axis. Writes regions.bed, intervals.tsv and variants.tsv.
#
# Streams each chromosome's VCF from S3 with bcftools -R. That stream fails part-way often enough
# to matter: on the first run here, four of twenty-four contigs died in the first 2% and still
# exited 0, leaving files that looked plausible (chrX: 276 regions, 9 variants). A truncated fetch
# understates every count, which for a privacy claim errs in the dangerous direction, so each
# contig is verified against the last region it was asked for and retried until it reaches it.
#
#   ./fetch_variant_sites.sh <run_dir> <out_dir> [manifest]
set -u
RUN="${1:?run directory}"; OUT="${2:?output directory}"
MANIFEST="${3:-$(dirname "$0")/../manifests/human_nanopore.csv}"
HERE="$(cd "$(dirname "$0")" && pwd)"
U='https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/unrelated_samples_2504/allele_freq'
MAX_ATTEMPTS="${MAX_ATTEMPTS:-4}"
mkdir -p "$OUT/af"

command -v bcftools >/dev/null || { echo "bcftools not on PATH (try the dehumanize env)"; exit 1; }

python3 "$HERE/residue_intervals.py" --outdir "$RUN" --manifest "$MANIFEST" --out "$OUT" || exit 1
cut -f1 "$OUT/regions.bed" | sort -u > "$OUT/contigs.txt"

fetch_one() {
  local c="$1" attempt="$2"
  awk -v C="$c" '$1==C' "$OUT/regions.bed" > "$OUT/af/$c.bed"
  [ -s "$OUT/af/$c.bed" ] || return 0
  bcftools query -R "$OUT/af/$c.bed" -f '%CHROM\t%POS\t%INFO/AF\n' \
      "$U/1KGP.CHM13v2.0.$c.recalibrated.snp_indel.pass.withafinfo.vcf.gz" \
      > "$OUT/af/$c.tsv.part" 2>"$OUT/af/$c.err"
  mv -f "$OUT/af/$c.tsv.part" "$OUT/af/$c.tsv"
}

# Complete = bcftools reported no read error, and the stream got near the last region asked for.
# Both tests are needed. The error alone misses nothing seen so far but costs nothing to check;
# position alone gives false positives, because a region at the end of a chromosome can genuinely
# contain no variant (chrY here ends with 755 bp that 1000G simply has no call in). So position
# only condemns a contig when a lot of sequence is left unexplained, not a few hundred bases.
UNEXPLAINED_BP="${UNEXPLAINED_BP:-50000}"
is_complete() {
  local c="$1"
  [ -s "$OUT/af/$c.tsv" ] || return 1
  grep -q -i "BCF read error\|Failed to read BGZF\|truncated" "$OUT/af/$c.err" 2>/dev/null && return 1
  local lastvar unexplained
  lastvar=$(tail -1 "$OUT/af/$c.tsv" | cut -f2)
  [ -n "$lastvar" ] || return 1
  unexplained=$(awk -v L="$lastvar" '$2>L {s+=$3-$2} END {print s+0}' "$OUT/af/$c.bed")
  [ "$unexplained" -le "$UNEXPLAINED_BP" ]
}

failed=""
while read -r c; do
  done_it=0
  for attempt in $(seq 1 "$MAX_ATTEMPTS"); do
    is_complete "$c" && { done_it=1; break; }
    [ "$attempt" -gt 1 ] && echo "  $c: incomplete, retry $attempt"
    fetch_one "$c" "$attempt"
  done
  if is_complete "$c"; then
    echo "$c: $(wc -l < "$OUT/af/$c.tsv" | tr -d ' ') variants"
  else
    echo "$c: INCOMPLETE after $MAX_ATTEMPTS attempts"; failed="$failed $c"
  fi
done < "$OUT/contigs.txt"

if [ -n "$failed" ]; then
  echo "REFUSING to write variants.tsv: incomplete contigs:$failed"
  echo "Counts from a partial fetch understate the residue. Re-run; the complete contigs are kept."
  exit 2
fi
cat "$OUT"/af/*.tsv > "$OUT/variants.tsv"
echo "TOTAL $(wc -l < "$OUT/variants.tsv" | tr -d ' ') variants over $(wc -l < "$OUT/regions.bed" | tr -d ' ') regions"
