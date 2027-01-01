#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=1 FLINT_NUM_THREADS=1
: "${PY:=python3}"
export PY
for flag in -O -OO; do
 for file in src/*.py; do
  if "$PY" "$flag" "$file" 256 sample.dat >failure.log 2>&1; then exit 3; fi
  grep -q 'requires Python assertions' failure.log
  echo "rejected $file $flag"
 done
done
bash src/reproduce.sh compare
cat comparison.log
"$PY" records.py >records.log
bash src/reproduce.sh extras
bash extend.sh >extended.log
"$PY" reconstruct.py >reconstruction.log
"$PY" forcing.py >forcing.log
"$PY" shoot.py >shooting.log
mkdir diagnostic
cp -R src diagnostic/
(cd diagnostic && bash src/run_remote.sh && bash src/interval.sh && bash src/check_bounds.sh)
mkdir -p damaged/results/linuxA/validated
f=results/linuxA/validated/flux512.dat
sed '2s/[^ ]* [^ ]* [^ ]* [^ ]* [^ ]* [^ ]*$/1e-80 1e-80 1e-80 1e-80 1e-130 1/' "$f" >"damaged/$f"
(cd damaged
 cp ../results/linuxA/validated/{flux256,interval256}.dat results/linuxA/validated/
 if "$PY" ../src/summary.py >damage.log 2>&1; then exit 6; fi
 grep -q AssertionError damage.log)
echo 'rejected damaged residual'
