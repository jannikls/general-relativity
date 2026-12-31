#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
py=python3
exec > result/refined.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "${1:-arm}"
"$py" -B -c 'import numpy as np;print(np.__version__)'
for j in 4 2 1;do
 "$py" -B checks/prof.py "$j" dir 72 110 0,.1,.25,.4,.5,.53,.54,.55,.6,.63,.64,.65,.75,1,1.5,2,3 3
 "$py" -B checks/prof.py "$j" tra 58 88 3,5,8,12,20,40,100,200,400 3
done
