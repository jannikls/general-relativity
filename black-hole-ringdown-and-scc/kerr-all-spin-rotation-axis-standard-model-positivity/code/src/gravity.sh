#!/bin/bash
source src/env.sh
c++ -O3 -std=c++17 -pthread $flags src/gain.cpp -lflint -lmpfr -lgmp -o gain
for b in 256 512; do
 export BITS=$b
 mkdir -p result/$b
 (cd result/$b
  echo "ground $b"; date -u
  "$py" ../../src/ang.py 0 1 > ang0.txt
  "$py" ../../src/ang.py 0 1 12 40 72 > angx0.txt
  "$py" ../../src/tailc.py > tailc.txt
  "$py" ../../src/boxes.py >jobs.txt
  test "$(wc -l <jobs.txt)" -eq 10010
  time ../../gain "$b" 2 <jobs.txt >gain.txt
  test "$(wc -l <gain.txt)" -eq 10010
 )
done
date -u; echo GRAVITY_OK
