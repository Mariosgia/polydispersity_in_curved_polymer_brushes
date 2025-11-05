#!/bin/bash



di=(uni*)
for j in ${di[@]}; do
    cd $j
    files=(H*) 
    printf " # 1.Sigma 2.Height 3.EEZ height 4.F_1 5.F_2 6.F_tot 7.Mean Chain end distance 8.Percentage error 9.Conv. factor 10.U1 11.U2 12.z1 13.z2 14.H 15.K 16.Iter 17.Error_perc \n" > "./runs_details.dat"
    for i in ${files[@]}; do

        cd $i
      #  echo $i
        if [ -f "details.dat" ]; then
           last_line=$(tail -n 1 "details.dat")
           echo "${last_line}" >> "../runs_details.dat"
        fi

        
        cd ..
    done
    cd ..
done
