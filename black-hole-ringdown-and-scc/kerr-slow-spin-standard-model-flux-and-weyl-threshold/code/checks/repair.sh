#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
py=python3
exec > result/repair.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "${1:-arm}"
sed 's/10,13,17,22,30/22,30,38,45,52,60/' checks/eval.cpp > wide.cpp
for j in 4 2 1;do
 clang++ -O3 -std=c++17 -pthread -DJJ="$j" -Isrc -I/opt/homebrew/include -L/opt/homebrew/lib wide.cpp -lflint -lmpfr -lgmp -o "wide$j"
 "$py" -B checks/repair.py "$j" dir 72 110 0,.1,.25,.4,.5,.53,.54,.55,.6,.63,.64,.65,.75,1,1.5,2,3 3
done
