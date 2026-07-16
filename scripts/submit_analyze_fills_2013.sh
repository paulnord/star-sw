#!/bin/bash

# print_analyze_fill_submits_2013.sh
#
# Print one star-submit-template command per fill.
# It does not submit anything by itself.
#
# Usage:
#
#   ./print_analyze_fill_submits_2013.sh
#
# Print one fill:
#
#   ./print_analyze_fill_submits_2013.sh | grep 'FILL=fill17600'
#
# Submit one fill:
#
#   ./print_analyze_fill_submits_2013.sh | grep 'FILL=fill17600' | bash
#
# Submit all fills:
#
#   ./print_analyze_fill_submits_2013.sh | bash

DIR="${1:-/gpfs01/star/pwg_tasks/spin10/run2013trees}"
OUTLOCATION="${2:-/gpfs01/star/scratch/pnord/analyze_fills_run13}"
WORKDIR="${3:-/star/u/pnord/2026EEMCTreeMaking}"

TEMPLATE="scheduler/analyzeFillPi0_2013.xml"
RUNLISTDIR="run13_fill_lists"

for i in ${DIR}/fill*
do
    if [ ! -d "$i" ]; then
        continue
    fi

    fill=$(basename "$i")

    echo "$fill" | grep -E '^fill[0-9]+$' >/dev/null
    if [ $? -ne 0 ]; then
        continue
    fi

    # Only print commands for fills that have a matching local runlist.
    if [ ! -r "${WORKDIR}/${RUNLISTDIR}/${fill}.txt" ]; then
        echo "Skipping ${fill}: missing ${WORKDIR}/${RUNLISTDIR}/${fill}.txt" >&2
        continue
    fi

    echo "star-submit-template -template ${TEMPLATE} -entities LOCATION=${DIR} -entities OUTLOCATION=${OUTLOCATION} -entities WORKDIR=${WORKDIR} -entities FILL=${fill}"
done
