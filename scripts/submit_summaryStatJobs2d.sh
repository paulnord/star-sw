#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/scratch/${USER}/"
fi

if [ $# -ge 2 ]
then
  outDir=$2
else
  outDir="/gpfs01/star/scratch/${USER}/summaryStatistics"
fi

for i in ${DIR}/*
  do
    varRun=`echo $i | rev | cut -f1 -d"/" | rev`
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
    then 
        LOCATION=\"${DIR}\"
        OUTLOCATION=\"${outDir}\"
        echo star-submit-template -template scheduler/makeSummaryStatistics2d_2023.xml -entities LOCATION=${LOCATION} -entities OUTDIR=${OUTLOCATION} -entities RUN=${varRun} 

  fi

done

