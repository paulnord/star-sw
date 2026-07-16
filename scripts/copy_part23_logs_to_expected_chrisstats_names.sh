#!/bin/bash

# Run from the directory containing the 16* run directories.
# Example: /gpfs01/star/scratch/pnord

# Change these two lines to whatever the scraper expects:
DEST_LOG_NAME='run${run}ChrisStat.log'
DEST_ERR_NAME='run${run}ChrisStat.err'

cd /gpfs01/star/scratch/pnord/
for run in 16*; do
  [ "$run" = "16*" ] && continue
  [ ! -d "$run" ] && continue

  src_log="$run/log/output_${run}-part2_3.log"
  src_err="$run/log/output_${run}-part2_3.err"
  dest_dir="/gpfs01/star/scratch/pnord/ChrisSummaryStatistics/"

  mkdir -p "$dest_dir"

  # Expand the destination-name patterns using the current run number.
  dest_log=$(eval echo "$DEST_LOG_NAME")
  dest_err=$(eval echo "$DEST_ERR_NAME")

  echo "============================================================"
  echo "Run $run"
  echo "Destination: $dest_dir"

  if [ -f "$src_log" ]; then
    cp -p "$src_log" "$dest_dir/$dest_log"
    echo "Copied log:"
    echo "  $src_log"
    echo "  -> $dest_dir/$dest_log"
  else
    echo "MISSING log: $src_log"
  fi

  if [ -f "$src_err" ]; then
    cp -p "$src_err" "$dest_dir/$dest_err"
    echo "Copied err:"
    echo "  $src_err"
    echo "  -> $dest_dir/$dest_err"
  else
    echo "MISSING err: $src_err"
  fi
done
