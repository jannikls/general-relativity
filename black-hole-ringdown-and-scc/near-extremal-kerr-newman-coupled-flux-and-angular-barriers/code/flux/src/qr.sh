#!/bin/bash
set -eu
c++ -std=c++17 -O3 -pthread -fno-strict-aliasing qr.cpp -o qr
export DETAIL=1
for point in ".002 L.69" ".01 L.73"; do
  for mesh in "3 2 7 5.5 .75" "4 3 8 6 .75"; do
    time ./qr $point $mesh "$1"
  done
done
