#!/usr/bin/env bash
# Checks that one VCF read answered completely: the region query of one frequency VCF (donor_af,
# modules/hprc_donors.nf), or any other bcftools/tabix read whose result is otherwise taken on trust.
#
# A bcftools/tabix read can die partway through a file, print a read error to stderr and still exit 0, leaving a
# short result that looks like "these positions have no frequency". This compares what was asked of one file with
# what came back and fails loudly instead, and appends a counts row so a short result stays visible afterwards.
#
#   check_vcf_query.sh --file NAME --result result.tsv [--regions regions.tsv --contigs contigs.txt]
#       [--stderr err.txt] [--status N] [--min-span 0.9] [--min-rows 0] [--attempt 1] [--counts counts.tsv]
#
# --regions  contig<TAB>pos asked for, in the frequency VCFs' own contig names (all files); without --regions and
#            --contigs only the exit status, the stderr and --min-rows are checked
# --contigs  the contigs this one file contains (tabix -l), so a contig legitimately absent from it is not counted
# --result   what the query returned for this file: chrom<TAB>pos in the first two columns
# --stderr   stderr of the query; a read error there fails the check whatever the exit status was
# --min-rows the fewest rows the result must have (a read that dies at the first record leaves none)
# --min-span the smallest share of a contig's requested positions that must lie at or before the last position
#            returned for it (0 disables the check; a contig that returned nothing has a span of 0)
#
# Exit 0 if the file answered completely enough, 1 otherwise (the reason on stderr and in the counts row).
set -u

file=""; regions=""; contigs=""; result=""; errfile=""; counts=""; status=0; min_span=0.9; min_rows=0; attempt=1
while [ $# -gt 0 ]; do
    case "$1" in
        --file) file=$2; shift 2 ;;
        --regions) regions=$2; shift 2 ;;
        --contigs) contigs=$2; shift 2 ;;
        --result) result=$2; shift 2 ;;
        --stderr) errfile=$2; shift 2 ;;
        --counts) counts=$2; shift 2 ;;
        --status) status=$2; shift 2 ;;
        --min-span) min_span=$2; shift 2 ;;
        --min-rows) min_rows=$2; shift 2 ;;
        --attempt) attempt=$2; shift 2 ;;
        -h|--help) sed -n '2,20p' "$0"; exit 0 ;;
        *) echo "check_vcf_query.sh: unknown argument $1" >&2; exit 2 ;;
    esac
done
for arg in file result; do
    eval "value=\$$arg"
    [ -n "$value" ] || { echo "check_vcf_query.sh: --$arg is required" >&2; exit 2; }
done
for path in "$regions" "$contigs" "$result"; do
    [ -z "$path" ] || [ -f "$path" ] || { echo "check_vcf_query.sh: no such file: $path" >&2; exit 2; }
done
if { [ -n "$regions" ] && [ -z "$contigs" ]; } || { [ -z "$regions" ] && [ -n "$contigs" ]; }; then
    echo "check_vcf_query.sh: --regions and --contigs go together" >&2; exit 2
fi

# scratch files beside the result (the task directory), so no temporary directory is needed
tmp="$(dirname "$result")/.check_vcf_query.$$"
mkdir -p "$tmp" || { echo "check_vcf_query.sh: cannot write beside $result" >&2; exit 2; }
trap 'rm -rf "$tmp"' EXIT

# the positions asked of this file: those whose contig the file contains (none without --regions)
: > "$tmp/req.tsv"
[ -z "$regions" ] || awk -F '\t' -v OFS='\t' 'NR == FNR { have[$1] = 1; next } ($1 in have) { req[$1]++ }
    END { for (c in req) print c, req[c] }' "$contigs" "$regions" > "$tmp/req.tsv"
# the last position the file returned on each contig
awk -F '\t' -v OFS='\t' '!/^#/ && NF >= 2 { if (!($1 in last) || $2 + 0 > last[$1]) last[$1] = $2 + 0 }
    END { for (c in last) print c, last[c] }' "$result" > "$tmp/last.tsv"
# per contig: requested, and the share of those at or before the last position returned (0 if it returned nothing)
: > "$tmp/span.tsv"
[ -z "$regions" ] || awk -F '\t' -v OFS='\t' -v lastf="$tmp/last.tsv" -v reqf="$tmp/req.tsv" '
    FILENAME == lastf { last[$1] = $2 + 0; ret[$1] = 1; next }
    FILENAME == reqf { req[$1] = $2 + 0; next }
    ($1 in req) && ($1 in ret) && ($2 + 0 <= last[$1]) { below[$1]++ }
    END { for (c in req) print c, req[c], (c in ret) ? below[c] / req[c] : 0 }' \
    "$tmp/last.tsv" "$tmp/req.tsv" "$regions" > "$tmp/span.tsv"

contigs_queried=$(wc -l < "$tmp/req.tsv" | tr -d ' ')
requested=$(awk -F '\t' '{ n += $2 } END { print n + 0 }' "$tmp/req.tsv")
returned=$(awk '!/^#/ && NF >= 2 { n++ } END { print n + 0 }' "$result")
min_seen=$(awk -F '\t' -v OFS='\t' 'NR == 1 || $3 < m { m = $3; c = $1 } END { print (NR ? m "\t" c : "1\t") }' "$tmp/span.tsv")
span=${min_seen%%	*}
worst=${min_seen#*	}

reason=""
if [ "$status" -ne 0 ]; then
    reason="the query exited ${status}"
elif [ -n "$errfile" ] && [ -s "$errfile" ] && grep -Eqi \
        'read error|truncated|error reading|failed to read|unexpected end of file|no BGZF EOF marker|\[E::' "$errfile"; then
    reason="a read error on stderr: $(grep -Eim1 'read error|truncated|error reading|failed to read|unexpected end of file|no BGZF EOF marker|\[E::' "$errfile" | tr '\t' ' ')"
elif [ "$returned" -lt "$min_rows" ]; then
    reason="it returned ${returned} row(s), fewer than the ${min_rows} expected"
elif [ "$requested" -gt 0 ] && awk -v s="$span" -v m="$min_span" 'BEGIN { exit !(s < m) }'; then
    if [ "$returned" -eq 0 ]; then
        reason="it returned nothing for ${requested} position(s) on ${contigs_queried} of its contig(s)"
    else
        reason=$(printf 'the result stops early on %s: only %.4f of its requested positions are at or before the last one returned (--af_min_span %s)' \
            "$worst" "$span" "$min_span")
    fi
fi

state=ok
[ -n "$reason" ] && state=failed
[ "$requested" -eq 0 ] && [ -z "$reason" ] && state=no_regions
if [ -n "$counts" ]; then
    [ -s "$counts" ] || printf 'file\tcontigs_queried\tregions_requested\tpositions_returned\tmin_span\tattempt\tstatus\treason\n' > "$counts"
    printf '%s\t%s\t%s\t%s\t%.4f\t%s\t%s\t%s\n' "$file" "$contigs_queried" "$requested" "$returned" "$span" "$attempt" "$state" "${reason:-}" >> "$counts"
fi
if [ -n "$reason" ]; then
    echo "check_vcf_query.sh: ${file} answered incompletely (attempt ${attempt}): ${reason}; ${returned} position(s) returned for ${requested} requested" >&2
    exit 1
fi
exit 0
