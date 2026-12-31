#!/bin/bash
source src/env.sh
c++ -O3 -std=c++17 $flags src/gends.cpp -lflint -lmpfr -lgmp -o gends
for b in 256 512;do
 ./gends "$b"
 BITS=$b "$py" src/ends.py
done
date -u;echo ENDS_OK
