#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/scratch/${USER}/"
fi

if [ $# -ge 2 ]
then
  ARCHIVE_DIR=$2
else
  ARCHIVE_DIR="/gpfs01/star/pwg_tasks/spin10/run2013trees/fill*/"
fi

cd ${DIR}
newRunList=(14*)
  
for element in ${newRunList[*]}; do
    echo echo $element           # show index
    other=`ls -d ${ARCHIVE_DIR}/$element`
    echo echo $other
    difference=`diff $element $other | grep "Only in ${element}"`
    
    for file in $difference
      do
        if [[ "$file" == *"physics"* ]]; then
          echo cp ${DIR}/${element}/${file} ${other}
        fi
      done


    other=`ls -d ${ARCHIVE_DIR}/${element}`
    echo echo $other/log
    difference=`diff ${element}/log ${other}/log | grep "Only in ${element}"`
    
    for file in $difference
      do
        if [[ "$file" == *"physics"* ]]; then
          echo cp ${DIR}/${element}/log/${file} ${other}/log
        fi
      done
done
