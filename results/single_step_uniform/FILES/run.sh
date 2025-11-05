#!/bin/bash
g++ -Ofast solver_chain.c++ -o out
./out $1 $2 $3
