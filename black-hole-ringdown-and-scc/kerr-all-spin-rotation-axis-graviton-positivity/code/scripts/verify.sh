#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
py="${PYTHON:-python3}"
mkdir -p results
cp lean/Rows.lean results/Rows.before
cp data/cover.csv results/cover.before
"$py" src/assemble.py --reference | tee results/assembly.log
cmp results/Rows.before lean/Rows.lean
cmp results/cover.before data/cover.csv
"$py" src/validate.py | tee results/validate.log
"$py" src/cover.py >results/table.md
for opt in -O -OO; do
  n=0
  for f in $(grep -l '^if not __debug__:' src/*.py); do
    if "$py" "$opt" "$f" >results/control.txt 2>&1; then exit 1; fi
    grep -q 'Verification requires Python assertions' results/control.txt
    n=$((n+1))
  done
  test "$n" = 15
  echo "PASS $n modules blocked $opt"
done
for b in 256 512; do
 "$py" scripts/small.py "$b" |tee results/tail-$b.log
 "$py" scripts/independent.py "$b" logs/C |tee results/independent-$b.log
 "$py" scripts/frobenius.py "$b" logs/C |tee results/points-$b.log
done
"$py" -u scripts/analytic.py |tee results/analytic.log
