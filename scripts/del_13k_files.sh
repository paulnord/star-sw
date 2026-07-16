#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/scratch/${USER}/"
fi

for i in ${DIR}/*
  do
    varRun=`echo $i | rev | cut -f1 -d"/" | rev`
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
        ls -lh $i/*Part1* | grep " 13K" | while read -r line; do
          xyzzy=`echo $line | rev | cut -f1 -d" " | rev`
          if [[ "$xyzzy" == *"bad_file"* ]]; then
            echo not moving $xyzzy 
          else
            echo rm $xyzzy 
            #rm $xyzzy 
          fi
        done
    fi
  done

