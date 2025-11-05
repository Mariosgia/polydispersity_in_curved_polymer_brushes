#!/bin/bash

di="$1"

cd $di
files=(H*) 

printf " # 1.Sigma 2.Height 3.EEZ height 4.F_1 5.F_2 6.F_tot 7.Mean Chain end distance 8.Percentage error 10.Conv. factor 13.U1 14.U2 15.z1 16.z2 17.H 18.K 19.Iter \n" > "./runs_details.dat"


for i in ${files[@]}; do

    cd $i
    echo $i
    last_line=$(tail -n 1 "details.dat")
    echo "${last_line}" >> "../runs_details.dat"

    cd ..
done
cd ..

