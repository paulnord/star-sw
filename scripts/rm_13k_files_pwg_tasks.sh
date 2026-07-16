#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/pwg_tasks/spin10/run2013trees/"
fi

for i in ${DIR}/fill*/*
  do
    varRun=`echo $i | rev | cut -f1 -d"/" | rev`
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
        ls -lh $i/*Part1* | grep " 13K" | while read -r line; do
          xyzzy=`echo $line | rev | cut -f1 -d" " | rev`
          if [[ "$xyzzy" == *"bad_file"* ]]; then
            echo echo not moving $xyzzy 
          else
            echo rm $xyzzy ${xyzzy}_bad_file
            #mv $xyzzy ${xyzzy}_bad_file
            p2=`echo $xyzzy | rev | cut -c 7- | rev`
            #echo mv ${p2}2.TSIU.root ${p2}2.TSIU.root_bad_file
            #mv ${p2}2.TSIU.root ${p2}2.TSIU.root_bad_file
            #echo mv ${p2}3.TSIU.root ${p2}3.TSIU.root_bad_file
            #mv ${p2}3.TSIU.root ${p2}3.TSIU.root_bad_file
          fi
        done
    fi
  done

