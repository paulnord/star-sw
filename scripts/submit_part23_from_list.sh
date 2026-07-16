#!/bin/bash

if [ $# -ge 1 ]
then
  RUN_LIST=$1
else
  RUN_LIST="run_list.txt"
fi

LOCATION=/gpfs01/star/scratch/$USER
OUTDIR=/gpfs01/star/scratch/$USER/log_part23
SUMMARYDIR=/gpfs01/star/scratch/$USER/summaryStatistics
CHRISDIR=/gpfs01/star/scratch/$USER/ChrisSummaryStatistics

for DIR in "$LOCATION" "$OUTDIR" "$SUMMARYDIR" "$CHRISDIR"
do
    if [ ! -d "$DIR" ]; then
        echo "Creating $DIR"
        mkdir -p "$DIR"
    fi

    if [ ! -d "$DIR" ]; then
        echo "ERROR: failed to create $DIR"
        exit 1
    fi
done

CMD1="star-submit-template -template scheduler/makePart2n3_2026.xml -entities USER=$USER -entities RUN="

RUNS=`cat ${RUN_LIST}`

for varRun in ${RUNS}
  do
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
         echo $CMD1${varRun}
    fi
done

