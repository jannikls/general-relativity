#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$PWD" PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
date -u
for b in 256 512; do
 export BITS=$b
 (cd angular/$b; "$py" ../../scatter.py >scatter.txt)
done
date -u; echo DONE
