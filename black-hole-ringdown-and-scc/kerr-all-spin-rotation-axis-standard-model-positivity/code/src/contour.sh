#!/bin/bash
source src/env.sh
for name in ray matter; do
 c++ -O3 -std=c++17 -pthread $flags "src/$name.cpp" -lflint -lmpfr -lgmp -o "$name"
done
for b in 256 512;do
 date -u
 time ./ray "$b" 2 10 >"result/$b/ray.txt"
 cat "result/$b/ray.txt"
 time ./matter "$b" 2 >"result/$b/matter.txt"
 wc -l "result/$b/matter.txt"
done
date -u; echo CONTOUR_OK
