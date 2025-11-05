#!/bin/bash
g++ -Ofast solver_chain_zero_simpson_2.c++ -o out
./out $1 $2 $3
