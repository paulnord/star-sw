#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/pwg_tasks/spin10/run2013trees"
fi

for i in ${DIR}/fill*
  do
    fill=`echo $i | rev | cut -f1 -d"/" | rev`
    echo "root4star -b -q macros/runPi0selector2013.C\(fileList\=\\\"${fill}.txt\\\"\,outputFileName\=\\\"${fill}.root\\\"\) >& ${fill}.log &"
done

