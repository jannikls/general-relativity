#!/bin/sh
set -eu
c++ -O2 -std=c++17 batch.cpp -o batch
for q in 0.96502052040 0.96502052049; do
 for l in 0 1 2 3 4 5 6 7 8 9; do
  case $l in
  0) j=-12 ;;
  1) j=-2 ;;
  2) j=0 ;;
  3) j=3 ;;
  *) j=$((l+1)) ;;
  esac
  p=256; order=148; if [ "$l" -ge 7 ];then p=512; order=154;fi
  echo "./panels $q $l 0 $p $order 112 .0009765625 $j 12 > raw/$q-$l-0.log"
 done
done | ./batch
