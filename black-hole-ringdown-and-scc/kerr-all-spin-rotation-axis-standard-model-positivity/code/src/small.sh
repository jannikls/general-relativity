#!/bin/bash
source src/env.sh
for name in small extra;do
 c++ -O3 -std=c++17 -pthread $flags "src/$name.cpp" -lflint -lmpfr -lgmp -o "$name"
done
for b in 256 512;do
 date -u
 ./small "$b" 2 10 >"result/$b/small.txt"
 cat "result/$b/small.txt"
 ./extra "$b" 2 >"result/$b/extra.txt"
done
echo SMALL_OK
