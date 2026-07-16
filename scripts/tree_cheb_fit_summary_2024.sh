#!/bin/bash

if [ $# -ge 1 ]
then
  DIR=$1
else
  DIR="/gpfs01/star/scratch/$USER/"
fi

if [ $# -ge 2 ]
then
  commonLog=$2
else
  commonLog="/gpfs01/star/scratch/$USER/"
fi

scanDir="/star/u/pnord/"
scanFile=select_physics_run15_files.txt

#runLogDb="/star/u/pnord/run_log_dataminer/run15_PP-PP_db.csv"
runLogDb="/star/u/pnord/tree_summary_run15.csv"

runLogDbHeader=`grep starttime $runLogDb`

echo -n varRun, Local, HPSS, 
echo -n part1, part1Entries, 
echo -n part2, part2Entries, 
echo -n part3, part3Entries, num13Kfiles, 
echo -n adcLocal, adcHPSS, 
echo -n part1adc, part1EntriesAdc, 
echo -n part2adc, part2EntriesAdc, 
echo -n part3adc, part3EntriesAdc, num13KfilesAdc, 
echo -n pi0MeanMass, pi0MeanMassSigma, ntowers, ntowersErr, signalFraction, 
echo -n numPi0, entries, 
echo -n p0, p0err, p1, p1err, p2, p2err, p3, p3err, 
echo -n p4, p4err, p5, p5err, p6, p6err, p7, p7err, 
echo -n p8, p8err, p9, p9err, 
echo -n EHT0_trig, EHT0_trig_adc, 
echo -n LOCATION, 
echo ${runLogDbHeader}

for i in ${DIR}/1*
  do
    varRun=`echo $i | rev | cut -f1 -d"/" | rev`
    #if [ [ -d $i ] & [ $varRun =~ '^0-9]+$' ] ]
    if [ -n "$varRun" ] && [ "$varRun" -eq "$varRun" ] 2>/dev/null;
      then
        part1=`ls -lh $i/ 2> /dev/null | grep -v adc | grep Part1 | grep -v " 13K" -c`
        part2=`ls $i/ 2> /dev/null | grep -v adc | grep Part2 -c`
        part3=`ls $i/ 2> /dev/null | grep -v adc | grep Part3 -c`
        num13Kfiles=`ls -lh $i/*Part1* 2> /dev/null | grep -v adc | grep " 13K" -c`
        part1adc=`ls -lh $i/ 2> /dev/null | grep -i adc | grep Part1 | grep -v " 13K" -c`
        part2adc=`ls $i/ 2> /dev/null | grep -i adc | grep Part2 -c`
        part3adc=`ls $i/ 2> /dev/null | grep -i adc | grep Part3 -c`
        num13KfilesAdc=`ls -lh $i/*Part1* 2> /dev/null |grep -i adc| grep " 13K" -c`

        #adcHPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep HPSS | wc -l`
        #adcLocal=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep local | wc -l`
        #Local=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep local | wc -l`
        #HPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep HPSS | wc -l`
        adcHPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep HPSS |grep P1 | grep st_physics_adc_1 | wc -l`
        adcLocal=`grep ${varRun} ${scanDir}/${scanFile} | grep adc | grep local |grep P1 | grep st_physics_adc_1 | wc -l`
        Local=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep local |grep P1 | grep st_physics_1 | wc -l`
        HPSS=`grep ${varRun} ${scanDir}/${scanFile} | grep -v adc | grep HPSS |grep P1 | grep st_physics_1 | wc -l`

        
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep part1Chain | grep -v adc`
        part1Entries=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep part1Chain | grep adc`
        part1EntriesAdc=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep part2Chain | grep -v adc`
        part2Entries=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep part2Chain | grep adc`
        part2EntriesAdc=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep part3Chain | grep -v adc`
        part3Entries=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep part3Chain | grep adc`
        part3EntriesAdc=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "pi0 mean mass1 is"`
        pi0MeanMass=`echo $tmp | rev | cut -f1 -d"s" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "pi0 mean mass1 error"`
        pi0MeanMassSigma=`echo $tmp | rev | cut -f1 -d"s" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "ntowers1 mean is"`
        ntowers=`echo $tmp | rev | cut -f1 -d"s" | rev`
        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "ntowers1 mean error"`
        ntowersErr=`echo $tmp | rev | cut -f1 -d"s" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "signal fraction"`
        signalFraction=`echo $tmp | rev | cut -f1 -d"=" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "of pi0"`
        numPi0=`echo $tmp | rev | cut -f1 -d"=" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "entries ="`
        entries=`echo $tmp | rev | cut -f1 -d"=" | rev`

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p0"| tail -n1`
        tmp_s=( $tmp )
        p0=${tmp_s[2]}
        p0err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p1"| tail -n1`
        tmp_s=( $tmp )
        p1=${tmp_s[2]}
        p1err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p2"| tail -n1`
        tmp_s=( $tmp )
        p2=${tmp_s[2]}
        p2err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p3"| tail -n1`
        tmp_s=( $tmp )
        p3=${tmp_s[2]}
        p3err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p4"| tail -n1`
        tmp_s=( $tmp )
        p4=${tmp_s[2]}
        p4err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p5"| tail -n1`
        tmp_s=( $tmp )
        p5=${tmp_s[2]}
        p5err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p6"| tail -n1`
        tmp_s=( $tmp )
        p6=${tmp_s[2]}
        p6err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p7"| tail -n1`
        tmp_s=( $tmp )
        p7=${tmp_s[2]}
        p7err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p8"| tail -n1`
        tmp_s=( $tmp )
        p8=${tmp_s[2]}
        p8err=${tmp_s[3]}

        tmp=`cat ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null| grep "p9"| tail -n1`
        tmp_s=( $tmp )
        p9=${tmp_s[2]}
        p9err=${tmp_s[3]}

        tmp=`grep EHT0 ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null | grep regular`
        EHT0_triggers=`echo $tmp | rev | cut -f1 -d":" | rev`
        tmp=`grep EHT0 ${commonLog}/output_${varRun}-summaryStatistics2024.log 2> /dev/null | grep adc`
        EHT0_triggers_adc=`echo $tmp | rev | cut -f1 -d":" | rev`


        db=`grep ${varRun}, ${runLogDb}`

        echo -n ${varRun}, ${Local}, ${HPSS}, 
        echo -n ${part1}, ${part1Entries}, 
        echo -n ${part2}, ${part2Entries}, 
        echo -n ${part3}, ${part3Entries}, ${num13Kfiles}, 
        echo -n ${adcLocal}, ${adcHPSS}, 
        echo -n ${part1adc}, ${part1EntriesAdc}, 
        echo -n ${part2adc}, ${part2EntriesAdc},
        echo -n ${part3adc}, ${part3EntriesAdc}, 
        echo -n ${num13KfilesAdc}, 
        echo -n $pi0MeanMass, $pi0MeanMassSigma, $ntowers, $ntowersErr, $signalFraction, 
        echo -n $numPi0, $entries, 
        echo -n $p0, $p0err, $p1, $p1err, $p2, $p2err, $p3, $p3err, 
        echo -n $p4, $p4err, $p5, $p5err, $p6, $p6err, $p7, $p7err, 
        echo -n $p8, $p8err, $p9, $p9err,
        echo -n $EHT0_triggers, $EHT0_triggers_adc, 
        echo -n ${i},
        echo ${db}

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
        p4=""
        p4err=""
        p5=""
        p5err=""
        p6=""
        p6err=""
        p7=""
        p7err=""
        p8=""
        p8err=""
        p9=""
        p9err=""
        EHT0_triggers=""
        EHT0_triggers_adc=""
        db=""



  fi
done

