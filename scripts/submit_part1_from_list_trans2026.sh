#!/bin/bash

if [ $# -ge 1 ]
then
  RUN_LIST=$1
else
  RUN_LIST="run_list.txt"
fi

LOCATION=/gpfs01/star/scratch/$USER/

# Check if the directory exists
if [ ! -d "$LOCATION" ]; then
    mkdir -p "$LOCATION"
fi

mkdir -p "$LOCATION"/log


CMD1="star-submit-template -u ie -template scheduler/makePart1xrootd_localstroot_Run15_2026t.xml -entities USER=$USER -entities RUN="

RUNS=`cat ${RUN_LIST}`

for varRun in ${RUNS}
  do
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
          echo $CMD1${varRun}
    fi
done

