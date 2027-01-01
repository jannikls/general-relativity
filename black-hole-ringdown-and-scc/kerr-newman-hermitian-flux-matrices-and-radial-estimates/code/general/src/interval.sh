#!/bin/bash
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
mkdir interval
cd interval
for bits in 256 512; do
    "$PY" -B -u ../src/interval_flux.py "$bits" "interval$bits.dat" > "interval$bits.log"
    tail -2 "interval$bits.log"
done
