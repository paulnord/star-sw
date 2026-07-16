#!/bin/bash

# make_fill_lists_2013.sh
#
# Create one editable file list per fill:
#
#   Fill17384.txt
#
# Each line is a run-level wildcard:
#
#   /gpfs01/star/pwg_tasks/spin10/run2013trees/fill17384/14105019/*.EEmcTree_Part1.root
#
# Usage:
#
#   ./make_fill_lists_2013.sh
#
# or:
#
#   ./make_fill_lists_2013.sh \
#     /gpfs01/star/pwg_tasks/spin10/run2013trees \
#     /gpfs01/star/scratch/pnord/analyze_fills_run13/fill_lists

TREE_DIR="${1:-/gpfs01/star/pwg_tasks/spin10/run2013trees}"
LIST_DIR="${2:-./run13_fill_lists}"
PATTERN="${3:-*.EEmcTree_Part1.root}"

mkdir -p "$LIST_DIR"

if [ ! -d "$TREE_DIR" ]; then
    echo "ERROR: TREE_DIR is not a directory: $TREE_DIR"
    exit 1
fi

echo "Tree dir: $TREE_DIR"
echo "List dir: $LIST_DIR"
echo "Pattern:  $PATTERN"
echo

find "$TREE_DIR" -maxdepth 1 -type d -name "fill*" \
    | sort \
    | grep -E '/fill[0-9]+$' |
while read FILLDIR; do
    FILL=$(basename "$FILLDIR")
    FILLNUM=${FILL#fill}
    OUTFILE="$LIST_DIR/fill${FILLNUM}.txt"

    echo "Creating $OUTFILE"

    : > "$OUTFILE"

    find "$FILLDIR" -maxdepth 1 -mindepth 1 -type d \
        | sort \
        | while read RUNDIR; do
            RUN=$(basename "$RUNDIR")

            echo "$RUN" | grep -E '^[0-9]{8}$' >/dev/null
            if [ $? -ne 0 ]; then
                continue
            fi

            echo "${RUNDIR}/${PATTERN}" >> "$OUTFILE"
        done

    echo -n "  lines: "
    wc -l "$OUTFILE"
done	
