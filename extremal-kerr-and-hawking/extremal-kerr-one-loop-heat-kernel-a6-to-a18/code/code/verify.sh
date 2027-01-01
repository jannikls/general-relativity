#!/bin/bash
set -euo pipefail
python -c 'if not __debug__: raise SystemExit("Disable optimized Python before verification")'
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
for setname in alpha beta gamma; do
    for part in 0 1; do
        python code/grid.py "$setname" "$part" > expected.txt
        cut -d' ' -f1,2 data/samples/"$setname"."$part".txt | cmp - expected.txt
    done
    python code/exact.py "$setname"
    python code/balls.py "$setname"
done
cp coefficients.csv reference.csv
python code/summary.py
cmp coefficients.csv reference.csv
python code/reconcile.py
python code/alternative/reconstruct.py data/alternative/independent.txt
python code/alternative/identities.py
