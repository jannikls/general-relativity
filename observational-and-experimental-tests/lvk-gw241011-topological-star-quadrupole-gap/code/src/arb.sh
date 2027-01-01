#!/usr/bin/env bash
set -euo pipefail
export FLINT_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python src/guard.py reference
python src/balls.py > arb.log
cmp arb.log evidence/arb-first.log
cat arb.log
