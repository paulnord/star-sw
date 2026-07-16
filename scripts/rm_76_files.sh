#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/scratch/${USER}/"
  #DIR="/gpfs01/star/pwg_tasks/spin10/run2013trees/"
fi

#for i in ${DIR}/fill*/*
for i in ${DIR}/*
  do
    varRun=`echo $i | rev | cut -f1 -d"/" | rev`
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
        ls -lh $i/*Part2* | grep " 76 " | while read -r line; do
          xyzzy=`echo $line | rev | cut -f1 -d" " | rev`
          echo rm $xyzzy 
          p2=`echo $xyzzy | rev | cut -c 12- | rev`
          echo rm ${p2}3.TSIU.root
        done
    fi
  done

