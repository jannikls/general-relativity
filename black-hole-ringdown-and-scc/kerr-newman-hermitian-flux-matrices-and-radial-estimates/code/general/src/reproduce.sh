#!/bin/bash
# Authoritative numerical and exact replays in a private remote directory.
# Call with 'worker' on each host and 'extras' on linuxA.
set -euo pipefail
set -C
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=1 FLINT_NUM_THREADS=1
: "${PY:=python3}"
export PY
case "$1" in
  worker)
    mkdir evidence
    (
      cd evidence
      "$PY" -B -u ../src/exact.py > algebra.log
      "$PY" -B -u ../src/separation.py > separation.log
      for bits in 256 512; do
          "$PY" -B -u ../src/spectrum.py "$bits" "spectrum$bits.dat" > "spectrum$bits.log"
      done
    )
    bash src/geometry.sh
    bash src/validated.sh
    ;;
  extras)
    "$PY" -B -u src/chiral.py > chiral.log
    "$PY" -B -u src/independent.py > independent.log
    ;;
  compare)
    "$PY" -B -u src/compare.py > comparison.log
    "$PY" -B -u src/summary.py > summary.log
    ;;
  *) exit 2 ;;
esac
