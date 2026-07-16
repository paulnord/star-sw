#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/pwg_tasks/spin10/run2013trees/"
fi

if [ $# -ge 2 ]
then
  commonLog=$2
else
  commonLog="/gpfs01/star/pwg_tasks/spin10/summaryStatistics/"
fi

#scanDir="/star/u/agibson/2013Pi0s/"
scanDir="/star/u/pnord/"
#scanFile="run13_pp510_MuDust_20210527Snapshot_Period*.out"
#scanFile=run13_pp510_MuDust_20220524Snapshot.out
#scanFile=run13_pp510_MuDst_20220607Snapshot.out
#scanFile=run13_pp510_MuDust_20220627Snapshot.out
#scanFile=run13_pp510_MuDst_20221104Snapshot.out
scanFile=run15_pp_P16id_MuDst_20230512Snapshot.out

#runLogDb="/star/u/pnord/2021EEMCTreeMaking_take2/run13_db-fixed.csv"
runLogDb="/star/u/pnord/run_log_dataminer/run15_PP-PP_db.csv"


runLogDbHeader=`grep starttime $runLogDb`

echo varRun, Local, HPSS, part1, part1Entries, part3, part3Entries, num13Kfiles, adcLocal, adcHPSS, part1adc, part1EntriesAdc, part3adc, part3EntriesAdc, num13KfilesAdc, pi0MeanMass, pi0MeanMassSigma, ntowers, ntowersErr, signalFraction, numPi0, entries, p0, p0err, p1, p1err, p2, p2err, p3, p3err, EHT0_trig, EHT0_trig_adc, part2, part2Entries, part2adc, part2EntriesAdc, ${runLogDbHeader}, dir

for i in ${DIR}/16*
  do
    varRun=`echo $i | rev | cut -f1 -d"/" | rev`
    #if [ [ -d $i ] & [ $varRun =~ '^0-9]+$' ] ]
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
        part1=`ls -lh $i/ | grep -v adc | grep Part1 | grep -v " 13K" -c`
        part2=`ls $i/ | grep -v adc | grep Part2 -c`
        part3=`ls $i/ | grep -v adc | grep Part3 -c`
        num13Kfiles=`ls -lh $i/*Part1* | grep -v adc | grep " 13K" -c`
        part1adc=`ls -lh $i/ | grep -i adc | grep Part1 | grep -v " 13K" -c`
        part2adc=`ls $i/ | grep -i adc | grep Part2 -c`
        part3adc=`ls $i/ | grep -i adc | grep Part3 -c`
        num13KfilesAdc=`ls -lh $i/*Part1* |grep -i adc| grep " 13K" -c`

        #adcHPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep HPSS | wc -l`
        #adcLocal=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep local | wc -l`
        #Local=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep local | wc -l`
        #HPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep HPSS | wc -l`
        adcHPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep HPSS |grep P14 | grep st_physics_adc_1 | wc -l`
        adcLocal=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep local |grep P14 | grep st_physics_adc_1 | wc -l`
        Local=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep local |grep P14 | grep st_physics_1 | wc -l`
        HPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep HPSS |grep P14 | grep st_physics_1 | wc -l`

        
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep part1Chain | grep -v adc`
        part1Entries=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep part1Chain | grep adc`
        part1EntriesAdc=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep part2Chain | grep -v adc`
        part2Entries=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep part2Chain | grep adc`
        part2EntriesAdc=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep part3Chain | grep -v adc`
        part3Entries=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep part3Chain | grep adc`
        part3EntriesAdc=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "pi0 mean mass1 is"`
        pi0MeanMass=`echo $tmp | rev | cut -f1 -d"s" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "pi0 mean mass1 error"`
        pi0MeanMassSigma=`echo $tmp | rev | cut -f1 -d"s" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "ntowers1 mean is"`
        ntowers=`echo $tmp | rev | cut -f1 -d"s" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "ntowers1 mean error"`
        ntowersErr=`echo $tmp | rev | cut -f1 -d"s" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "signal fraction"`
        signalFraction=`echo $tmp | rev | cut -f1 -d"=" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "of pi0"`
        numPi0=`echo $tmp | rev | cut -f1 -d"=" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "entries ="`
        entries=`echo $tmp | rev | cut -f1 -d"=" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "p0"`
        tmp_s=( $tmp )
        p0=${tmp_s[2]}
        p0err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "p1"`
        tmp_s=( $tmp )
        p1=${tmp_s[2]}
        p1err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "p2"`
        tmp_s=( $tmp )
        p2=${tmp_s[2]}
        p2err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-sum*2024.log | grep "p3"`
        tmp_s=( $tmp )
        p3=${tmp_s[2]}
        p3err=${tmp_s[3]}

        tmp=`grep EHT0 ${commonLog}/output_${varRun}-sum*2024.log 2> /dev/null | grep regular`
        EHT0_triggers=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`grep EHT0 ${commonLog}/output_${varRun}-sum*2024.log 2> /dev/null | grep adc`
        EHT0_triggers_adc=`echo $tmp | rev | cut -f1 -d":" | rev`


        db=`grep ${varRun} ${runLogDb}`

        echo -n ${varRun}, ${Local}, ${HPSS}, ${part1}, ${part1Entries}, ${part3}, ${part3Entries}, ${num13Kfiles}, ${adcLocal}, ${adcHPSS}, ${part1adc}, ${part1EntriesAdc}, ${part3adc}, ${part3EntriesAdc}, ${num13KfilesAdc}, 
        echo -n $pi0MeanMass, $pi0MeanMassSigma, $ntowers, $ntowersErr, $signalFraction, $numPi0, $entries, $p0, $p0err, $p1, $p1err, $p2, $p2err, $p3, $p3err, 
        echo $EHT0_triggers, $EHT0_triggers_adc, ${part2}, ${part2Entries}, ${part2adc}, ${part2EntriesAdc}, $db
        echo "LOCATION," ${varRun}, ${i}

        #Clear variables so that they don't accidentally print a second time
        varRun=""
        Local=""
        HPSS=""
        part1=""
        part1Entries=""
        part3=""
        part3Entries=""
        num13Kfiles=""
        adcLocal=""
        adcHPSS=""
        part1adc=""
        part1EntriesAdc=""
        part3adc=""
        part3EntriesAdc=""
        num13KfilesAdc=""
        pi0MeanMass=""
        pi0MeanMassSigma=""
        ntowers=""
        ntowersErr=""
        signalFraction=""
        numPi0=""
        entries=""
        p0=""
        p0err=""
        p1=""
        p1err=""
        p2=""
        p2err=""
        p3=""
        p3err=""
        EHT0_triggers=""
        EHT0_triggers_adc=""
        db=""



  fi
done

