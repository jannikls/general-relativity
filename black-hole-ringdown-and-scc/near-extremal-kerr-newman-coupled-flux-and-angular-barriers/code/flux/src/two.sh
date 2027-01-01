#!/bin/bash
set -eu
uname -sm
c++ --version | sed '/^InstalledDir:/d'
c++ -O3 -std=c++17 -pthread -fno-strict-aliasing integrate.cpp -o sum
export DETAIL=1 SAFE=.30
for args in ".002 L.69" ".01 L.73"; do
  time ./sum $args 3 2 7 5.5 .75 "$1"
done
