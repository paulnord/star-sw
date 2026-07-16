#!/bin/bash

# check_run_list_against_st_physics_mudst_snapshot.sh
#
# Compare a specific run list against a STAR file-catalog MuDst snapshot.
#
# Run list format:
#   one run number per line
#
# Snapshot format:
#   path::filename::storage::collision::trgsetupname::filetype::esmd::eemc::sanity::runnumber
#
# Filters:
#   filename contains st_physics
#   filename ends in MuDst.root
#   collision=pp510
#   trgsetupname=pp500_production_2013
#   filetype=daq_reco_MuDst
#   esmd=1
#   eemc=1
#   sanity=1
#
# Usage:
#
#   ./check_run_list_against_st_physics_mudst_snapshot.sh \
#     run13_pp510_MuDst_15July2026Snapshot.out \
#     modified_runs.txt \
#     mudst_catalog_check_modified_runs
#
# Outputs:
#
#   mudst_catalog_check.tsv
#   matching_st_physics_mudst_all.out
#   matching_st_physics_mudst_hpss.out
#   matching_st_physics_mudst_local.out
#   runs_with_matching_mudst.txt
#   runs_missing_matching_mudst.txt

SNAPSHOT="${1:-run13_pp510_MuDst_15July2026Snapshot.out}"
RUN_LIST="${2:-run_list.txt}"
OUTDIR="${3:-mudst_catalog_check_st_physics}"

COLLISION_FILTER="${COLLISION_FILTER:-pp510}"
TRGSETUP_FILTER="${TRGSETUP_FILTER:-pp500_production_2013}"
FILETYPE_FILTER="${FILETYPE_FILTER:-daq_reco_MuDst}"
ESMD_FILTER="${ESMD_FILTER:-1}"
EEMC_FILTER="${EEMC_FILTER:-1}"
SANITY_FILTER="${SANITY_FILTER:-1}"

mkdir -p "$OUTDIR"

NEEDED_RUNS="$OUTDIR/needed_runs.txt"
REPORT="$OUTDIR/mudst_catalog_check.tsv"
MATCHES_ALL="$OUTDIR/matching_st_physics_mudst_all.out"
MATCHES_HPSS="$OUTDIR/matching_st_physics_mudst_hpss.out"
MATCHES_LOCAL="$OUTDIR/matching_st_physics_mudst_local.out"
GOODRUNS="$OUTDIR/runs_with_matching_mudst.txt"
BADRUNS="$OUTDIR/runs_missing_matching_mudst.txt"
LOG="$OUTDIR/mudst_catalog_check.log"

: > "$NEEDED_RUNS"
: > "$REPORT"
: > "$MATCHES_ALL"
: > "$MATCHES_HPSS"
: > "$MATCHES_LOCAL"
: > "$GOODRUNS"
: > "$BADRUNS"
: > "$LOG"

if [ ! -f "$SNAPSHOT" ]; then
    echo "ERROR: snapshot file not found: $SNAPSHOT"
    exit 1
fi

if [ ! -f "$RUN_LIST" ]; then
    echo "ERROR: run list not found: $RUN_LIST"
    exit 1
fi

echo "SNAPSHOT=$SNAPSHOT" | tee -a "$LOG"
echo "RUN_LIST=$RUN_LIST" | tee -a "$LOG"
echo "OUTDIR=$OUTDIR" | tee -a "$LOG"
echo "COLLISION_FILTER=$COLLISION_FILTER" | tee -a "$LOG"
echo "TRGSETUP_FILTER=$TRGSETUP_FILTER" | tee -a "$LOG"
echo "FILETYPE_FILTER=$FILETYPE_FILTER" | tee -a "$LOG"
echo "ESMD_FILTER=$ESMD_FILTER" | tee -a "$LOG"
echo "EEMC_FILTER=$EEMC_FILTER" | tee -a "$LOG"
echo "SANITY_FILTER=$SANITY_FILTER" | tee -a "$LOG"
echo "filename filter: contains st_physics and ends with MuDst.root" | tee -a "$LOG"
echo | tee -a "$LOG"

# Clean run list:
# accept first field if it is an 8-digit run number
awk '
    $1 ~ /^[0-9]{8}$/ {print $1}
' "$RUN_LIST" | sort -u > "$NEEDED_RUNS"

echo "Needed runs:" | tee -a "$LOG"
wc -l "$NEEDED_RUNS" | tee -a "$LOG"
echo | tee -a "$LOG"

awk \
-v needed="$NEEDED_RUNS" \
-v report="$REPORT" \
-v matches_all="$MATCHES_ALL" \
-v matches_hpss="$MATCHES_HPSS" \
-v matches_local="$MATCHES_LOCAL" \
-v collision_filter="$COLLISION_FILTER" \
-v trgsetup_filter="$TRGSETUP_FILTER" \
-v filetype_filter="$FILETYPE_FILTER" \
-v esmd_filter="$ESMD_FILTER" \
-v eemc_filter="$EEMC_FILTER" \
-v sanity_filter="$SANITY_FILTER" '
BEGIN {
    FS = "::"
    OFS = "\t"

    while ((getline r < needed) > 0) {
        wanted[r] = 1
        total_count[r] = 0
        hpss_count[r] = 0
        local_count[r] = 0
        storage_values[r] = ""
        first_hpss[r] = ""
        first_local[r] = ""
        first_any[r] = ""
    }
    close(needed)

    print "run", \
          "matching_st_physics_mudst_count", \
          "hpss_count", \
          "local_or_non_hpss_count", \
          "storage_values", \
          "status", \
          "first_hpss_example", \
          "first_local_example" > report
}

{
    path = $1
    filename = $2
    storage = $3
    collision = $4
    trgsetup = $5
    filetype = $6
    esmd = $7
    eemc = $8
    sanity = $9
    runnumber = $10

    if (!(runnumber in wanted)) next

    # Required file-name filters.
    if (filename !~ /st_physics/) next
    if (filename !~ /MuDst\.root$/) next

    # Descriptor filters.
    if (collision != collision_filter) next
    if (trgsetup != trgsetup_filter) next
    if (filetype != filetype_filter) next
    if (esmd != esmd_filter) next
    if (eemc != eemc_filter) next
    if (sanity != sanity_filter) next

    full = path "/" filename

    total_count[runnumber]++

    if (storage_values[runnumber] == "") {
        storage_values[runnumber] = storage
    } else if (("," storage_values[runnumber] ",") !~ ("," storage ",")) {
        storage_values[runnumber] = storage_values[runnumber] "," storage
    }

    if (first_any[runnumber] == "") {
        first_any[runnumber] = full " storage=" storage
    }

    print $0 >> matches_all

    if (storage == "HPSS") {
        hpss_count[runnumber]++
        if (first_hpss[runnumber] == "") {
            first_hpss[runnumber] = full
        }
        print $0 >> matches_hpss
    } else {
        local_count[runnumber]++
        if (first_local[runnumber] == "") {
            first_local[runnumber] = full " storage=" storage
        }
        print $0 >> matches_local
    }
}

END {
    for (r in wanted) {
        status = "OK"

        if (total_count[r] == 0) {
            status = "NO_MATCHING_ST_PHYSICS_MUDST"
        } else if (hpss_count[r] > 0 && local_count[r] > 0) {
            status = "OK_HPSS_AND_LOCAL"
        } else if (hpss_count[r] > 0) {
            status = "OK_HPSS_ONLY"
        } else if (local_count[r] > 0) {
            status = "OK_LOCAL_ONLY"
        }

        print r, \
              total_count[r], \
              hpss_count[r], \
              local_count[r], \
              storage_values[r], \
              status, \
              first_hpss[r], \
              first_local[r] >> report
    }
}
' "$SNAPSHOT"

{
    head -n 1 "$REPORT"
    tail -n +2 "$REPORT" | sort -k1,1
} > "$REPORT.tmp"
mv "$REPORT.tmp" "$REPORT"

awk -F '\t' 'NR > 1 && $6 != "NO_MATCHING_ST_PHYSICS_MUDST" {print $1}' "$REPORT" > "$GOODRUNS"
awk -F '\t' 'NR > 1 && $6 == "NO_MATCHING_ST_PHYSICS_MUDST" {print $1}' "$REPORT" > "$BADRUNS"

echo "Done." | tee -a "$LOG"
echo "Report:        $REPORT" | tee -a "$LOG"
echo "All matches:   $MATCHES_ALL" | tee -a "$LOG"
echo "HPSS matches:  $MATCHES_HPSS" | tee -a "$LOG"
echo "Local matches: $MATCHES_LOCAL" | tee -a "$LOG"
echo "Good runs:     $GOODRUNS" | tee -a "$LOG"
echo "Missing runs:  $BADRUNS" | tee -a "$LOG"

echo
echo "Status counts:"
awk -F '\t' 'NR > 1 {count[$6]++} END {for (s in count) print count[s], s}' "$REPORT" | sort -nr

echo
echo "First missing runs:"
head "$BADRUNS"
