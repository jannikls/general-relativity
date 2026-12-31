#!/bin/bash
source src/env.sh
for name in small extra wray weyl;do
 c++ -O3 -std=c++17 -pthread $flags "src/$name.cpp" -lflint -lmpfr -lgmp -o "$name"
done
for b in 256 512;do
 date -u
 for name in small extra wray weyl;do
  time ./"$name" "$b" 2 10 >"result/$b/$name.txt"
  head -1 "result/$b/$name.txt"
 done
done
date -u;echo WAVES_OK
