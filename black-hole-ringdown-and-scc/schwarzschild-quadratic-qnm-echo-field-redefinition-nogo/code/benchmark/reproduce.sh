#!/bin/sh
# From the working copy's root with FLINT 3.6 development headers installed.
set -eu
mkdir -p scratch
ulimit -s 65536
for limbs in 4 8
do
  exe=scratch/spin"$limbs"
  "${CXX:-c++}" -std=c++17 -O2 -DLIMBS="$limbs" ${CPPFLAGS:-} benchmark/qq.cpp ${LDFLAGS:-} -lflint -lmpfr -lgmp -pthread -o "$exe"
  for triple in '0 .373672 -.0889623' '.1 .388 -.088' '.2 .402 -.088' '.69 .5282 -.08116' '.7 .5326 -.0808'
  do
    set -- $triple
    echo "limbs=$limbs spin=$1"
    "$exe" a="$1" zr=0.5 N=52 M=32 q0=2 q=3 DG=35 DM=22 L=28 K=6 T=1 totonly=1 2 2 "$2" "$3"
  done
done
