#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/pwg_tasks/spin10/run2013trees/fill*/"
fi

   for i in ${DIR}/*                       #looks at each run in a directory.
      do
         varRun=`echo $i | rev | cut -f1 -d"/" | rev`
         if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null; then
            ls -lh $i/*Part1* 2>/dev/null | grep " 13K" | while read -r line; do
            badfile=`echo $line | rev | cut -f1 -d" " | rev`
            if [[ "$badfile" == *"_bad_file"* ]]; then                          # looks for a 13k file with "_bad_file" on the end.
               check=`echo $badfile | rev | cut --complement -c 1-9 | rev`      # cuts out the "_bad_file" portion in the file name
               ref=`ls $check 2>/dev/null`                                      # looks for a run file that matches the above file name
               if [ "$check" == "$ref" ]                                        # if they match, remove the 13k file leaving only the part 1 file
               then
                  echo echo $badfile
                  echo rm $badfile
               fi
            fi
            done

            ls -lh $i/*Part2* 2>/dev/null | grep " 76 " | while read -r line; do
            badfile=`echo $line | rev | cut -f1 -d" " | rev`
            if [[ "$badfile" == *"_bad_file"* ]]; then                          # looks for a 13k file with "_bad_file" on the end.
               check=`echo $badfile | rev | cut --complement -c 1-9 | rev`      # cuts out the "_bad_file" portion in the file name
               ref=`ls $check 2>/dev/null`                                      # looks for a run file that matches the above file name
               if [ "$check" == "$ref" ]                                        # if they match, remove the 13k file leaving only the part 1 file
               then
                  echo echo $badfile
                  echo rm $badfile
               fi
            fi
            done
         fi
      done
