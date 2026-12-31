#!/bin/bash
source src/env.sh
for n in tail rates ratesb; do
 c++ -O3 -std=c++17 -pthread -Isrc $flags "src/gravity/$n.cpp" -lflint -lmpfr -lgmp -o "$n"
done
for b in 256 512;do
 date -u
 mkdir -p repeat/$b
 ./tail "$b" 2 11 |tee repeat/$b/tail.txt
 for n in rates ratesb;do
  time ./"$n" "$b" 2 >repeat/$b/$n.txt
  wc -l repeat/$b/$n.txt
  if [[ $b == 512 ]]; then cmp repeat/$b/$n.txt data/gravity/$n.txt; echo "$n matches"; fi
 done
done
date -u;echo REPEAT_OK
