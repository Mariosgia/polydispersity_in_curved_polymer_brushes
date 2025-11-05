#!/bin/bash
# Function to compare floats using awk
function compare_floats() {
  
	echo $(awk -v num1="$1" -v num2="$2" 'BEGIN { if (num1 == num2) print 0; else if (num1 < num2) print 1; else print 2; }')
}

hhs=$(seq $3 0.005 $4) 

lim=0.000001 #Limit for convergence
sol=1 # 0 Melt 1 Good solvent
geo=$1 # 0 cylinder 1 sphere
ll=1000 #Number of point used to discretize
mesh_type=1 # 0 Uniform 1 Half-Cosine 2 Quarter-Cosine
lammax=0.01 #Maximum mixing rate 
qreadcumu=0 #0 Create N distribution internally 1 Read in cumulative distribution as "distribution_details.dat" 1st column N 2nd column cumulative 
prob_choice=0 #0 Schulz-Zimm 1 Uniform from nmin_uni to nmax_uni 2 Uniform three step

#Schulz-Zimm parameters
nmin_sch=0.0
nmax_sch=15
dw=$2


dn=0.0001 # Discretization of Ns in internally created distribution
prob_cutoff=0.005

if [[ "$(compare_floats "$dw" "1.02")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.005
elif [[ "$(compare_floats "$dw" "1.025")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.005
elif [[ "$(compare_floats "$dw" "1.05")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.001
elif [[ "$(compare_floats "$dw" "1.075")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.001
elif [[ "$(compare_floats "$dw" "1.1")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.0005
elif [[ "$(compare_floats "$dw" "1.125")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.0001
elif [[ "$(compare_floats "$dw" "1.15")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.0001
elif [[ "$(compare_floats "$dw" "1.175")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.0001
elif [[ "$(compare_floats "$dw" "1.2")" -eq 0 ]]; then
    dn=0.0001
    prob_cutoff=0.00001
fi

echo " dn $dn , cutoff $prob_cutoff"

#Uniform parameters
nmin_uni=0.9
nmax_uni=1.1
#exit(0)

#Two step parameters
a=0.1  #proportion of chain in first step compared to second step
n0=0.29  #nmax for first step
n1=0.91 #nmin for second step  
n2=1.28 #nmax for second step
small=0.00 # small number inbetween n0 and n1




if [ "$prob_choice" -eq 0 ] ; then
    di="schulz_dw_${dw}_geo_${geo}_sol_${sol}"
elif [ "$prob_choice" -eq 1 ] ; then
    di="uniform_nmin_${nmin_uni}_nmax_${nmax_uni}_geo_${geo}_sol_${sol}"
elif [ "$prob_choice" -eq 2 ] ; then
    di="uniform_n0_${n0}_n1_${n1}_n2_${n2}_small_${small}_geo_${geo}_sol_${sol}"
fi

mkdir $di
echo $di
cp ./FILES/solver_chain.c++ $di
cd $di
sed -i "s/.*int sol.*/int sol=$sol;/" solver_chain.c++ 
sed -i "s/.*const int ll=.*/const int ll=$ll;/" solver_chain.c++ 
sed -i "s/.*const double lim=.*/const double lim=$lim;/" solver_chain.c++ 
sed -i "s/.*int mesh_type=.*/int mesh_type=$mesh_type;/" solver_chain.c++ 
sed -i "s/.*double lammax=.*/double lammax=$lammax;/" solver_chain.c++ 
sed -i "s/.*const int qreadcumu=.*/const int qreadcumu=$qreadcumu;/" solver_chain.c++ 
sed -i "s/.*const double dn=.*/const double dn=$dn;/" solver_chain.c++ 
sed -i "s/.*int prob_choice=.*/int prob_choice=$prob_choice;/" solver_chain.c++ 
sed -i "s/.*double prob_cutoff=.*/double prob_cutoff=$prob_cutoff;/" solver_chain.c++ 
sed -i "s/.*double nmin_sch=.*/double nmin_sch=$nmin_sch;/" solver_chain.c++ 
sed -i "s/.*double nmax_sch=.*/double nmax_sch=$nmax_sch;/" solver_chain.c++ 
sed -i "s/.*double dw=.*/double dw=$dw;/" solver_chain.c++ 
sed -i "s/.*double nmin_uni=.*/double nmin_uni=$nmin_uni;/" solver_chain.c++ 
sed -i "s/.*double nmax_uni=.*/double nmax_uni=$nmax_uni;/" solver_chain.c++ 
sed -i "s/.*double a=.*/double a=$a;/" solver_chain.c++ 
sed -i "s/.*double n0=.*/double n0=$n0;/" solver_chain.c++ 
sed -i "s/.*double n1=.*/double n1=$n1;/" solver_chain.c++ 
sed -i "s/.*double n2=.*/double n2=$n2;/" solver_chain.c++ 
sed -i "s/.*double small=.*/double small=$small;/" solver_chain.c++ 
   
g++ -Ofast solver_chain.c++ -o out 
for num in $hhs; do


    hh=$(echo "$num" | awk '{printf "%.5f", $1}')
    if [ "$geo" -eq 0 ] ; then
        kk=0
    elif [ "$geo" -eq 1 ] ; then
        # Square the num if geo is not 0 or 1
        kk=$(echo "$hh" | awk '{printf "%.10f", $1 * $1}')
    fi
    
    nam="H_${hh}_K_${kk}"
    echo "H=${hh} and K=${kk}"
    #rm -r $nam
    mkdir $nam


    
    cp out $nam
    cd $nam
    nohup ./out $hh $kk 1 &
#    sleep 2 
    cd ..

done
cd ..
