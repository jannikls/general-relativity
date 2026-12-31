#!/bin/bash
# Vary angular cutoff, sampling mesh, energy truncation, y limits, and quadrature order.
set -euo pipefail
export TMPDIR="$PWD" OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
py=python3
exec > result/sensitivity.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "${1:-arm}"
sed -e 's/else 34\./else 44./' -e 's/\.16,\.6/\.14,.56/' -e 's/gl(0.2,2.5,nb)/gl(0.12,2.6,nb)/' checks/prof.py > alt.py
sed 's@checks/prof.py@alt.py@' checks/repair.py > repeat.py
xs=$("$py" -B -c 'print(",".join(str(x) for x in sorted(set([0,.1,.25,.4,.5,.528,.529,.530,.531,.54,.55,.6,.63,.631,.632,.633,.634,.64,.65,.75,1,1.5,2,3,3.6]+[(i+10)/1000 for i in range(0,200,20)]+[(i+25)/1000 for i in range(200,1000,50)]+[(i+50)/1000 for i in range(1000,3600,100)]))))')
for j in 4 2 1;do
 "$py" -B repeat.py "$j" dir 100 155 "$xs" 3
done
