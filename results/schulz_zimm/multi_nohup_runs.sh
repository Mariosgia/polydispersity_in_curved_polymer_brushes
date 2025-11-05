#!/bin/bash

dws=$(seq $1 0.005 $2) 

for num in $dws; do

  ./nohup_runs.sh 1 $num $3 $4

done
