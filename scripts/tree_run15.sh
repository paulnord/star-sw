#!/bin/bash

if [ $# -ge 1 ]
then
  RUN_NUMBER=$1
else
  RUN_NUMBER=17
fi

scanDir="/star/u/pnord/"
scanFile=select_physics_run15_files.txt

runLogDb="/star/u/pnord/run_log_dataminer/run15_PP-PP_db.csv

runLogDbHeader=`grep starttime $runLogDb`

echo varRun, Local, HPSS, adcLocal, adcHPSS, ${runLogDbHeader}

for varRun in ${RUN_NUMBER}
  do
    #if [ [ -d $i ] & [ $varRun =~ '^0-9]+$' ] ]
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
        adcHPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep HPSS |grep P14 | grep st_physics_adc_1 | wc -l`
        adcLocal=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep local |grep P14 | grep st_physics_adc_1 | wc -l`
        Local=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep local |grep P14 | grep st_physics_1 | wc -l`
        HPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep HPSS |grep P14 | grep st_physics_1 | wc -l`

        db=`grep ${varRun} ${runLogDb}`

        echo -n ${varRun}, ${Local}, ${HPSS}, ${adcLocal}, ${adcHPSS},  
        echo $db

        #Clear variables so that they don't accidentally print a second time
        varRun=""
        Local=""
        HPSS=""
        adcLocal=""
        adcHPSS=""
        db=""

  fi
done

