#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/pwg_tasks/spin10/run2013trees/"
fi

if [ $# -ge 2 ]
then
  outDir=$2
else
  outDir="/gpfs01/star/scratch/${USER}/Run13ChrisSummaryStatistics/"
fi

for FILL  in ${DIR}/fill*
  do
    for i in ${FILL}/*
      do
        varRun=`echo $i | rev | cut -f1 -d"/" | rev`
        if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
        then
            LOCATION=\"${FILL}\"
            OUTLOCATION=\"${outDir}\"
            echo star-submit-template -template scheduler/makeRun13ChrisStat2026.xml -entities LOCATION=${LOCATION} -entities OUTLOCATION=${OUTLOCATION} -entities RUN=${varRun} 

      fi
  done
done

