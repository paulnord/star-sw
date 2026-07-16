#!/bin/bash

if [ $# -ge 1 ]
then
  RUN_LIST=$1
else
  RUN_LIST="run_list.txt"
fi

LOCATION=/gpfs01/star/scratch/$USER
OUTDIR=/gpfs01/star/scratch/$USER/log_part23


# Check if the directory exists
if [ ! -d "$LOCATION" ]; then
    mkdir -p "$LOCATION"
    mkdir -p "$LOCATION/summaryStatistics"
    mkdir -p "$OUTDIR"
fi

# Check if the directory exists

if [ ! -d "$OUTDIR" ]; then
    mkdir -p "$OUTDIR"
    mkdir -p "$LOCATION/summaryStatistics"
fi


CMD1="star-submit-template -template scheduler/newMakePart2n3_2023.xml -entities USER=$USER -entities RUN="

RUNS=`cat ${RUN_LIST}`

for varRun in ${RUNS}
  do
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
         echo $CMD1${varRun}
    fi
done

