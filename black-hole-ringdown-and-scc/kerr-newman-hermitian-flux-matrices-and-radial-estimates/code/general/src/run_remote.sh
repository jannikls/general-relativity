#!/bin/bash
# Execute from a fresh private directory containing src/ on a worker.
set -euo pipefail
set -C
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=1 FLINT_NUM_THREADS=1
if [ "$(uname -s)" = Linux ]; then
    ulimit -v 1200000
    : "${PY:=$HOME/venv/bin/python}"
fi
: "${PY:?supply a Python environment containing numpy and python-flint}"
mkdir evidence
cd evidence
uname -s
date -u
"$PY" -B -u ../src/exact.py > algebra.log
"$PY" -B -u ../src/separation.py > separation.log
for bits in 256 512; do
    for test in spectrum flux; do
        name="$test$bits"
        "$PY" -B -u "../src/$test.py" "$bits" "$name.dat" > "$name.log"
        tail -2 "$name.log"
    done
done
date -u
