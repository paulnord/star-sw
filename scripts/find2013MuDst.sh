#!/bin/bash

if [ -z "$1" ]; then
    echo "Error: Please specify output file."
    echo "Usage: $0 run13_MuDst_catalog_snapshot.out"
    exit 1
fi

YEAR=2013
collision=pp510
OUTPUT_FILE="$1"

{
    echo "# STAR file catalog MuDst snapshot"
    echo "# YEAR=${YEAR}"
    echo "# Created: $(date)"
    echo "# Keys: path,filename,storage,collision"
} > "$OUTPUT_FILE"

for ((daynumber=1; daynumber<=366; daynumber++))
do
    echo "Running for daynumber ${daynumber}..."
    get_file_list.pl \
        -keys path,filename,storage,collision \
        -cond year=${YEAR},daynumber=${daynumber},collision=${collision} \
        -limit 0 \
        | grep MuDst \
        | tee -a "$OUTPUT_FILE"
done
