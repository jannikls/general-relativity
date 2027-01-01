#!/usr/bin/env bash
# Invoke from the extracted verification directory. Use a new workspace for every run.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
root=$PWD
mkdir results
cp -R src extra results/
cd results
export TMPDIR="$PWD" PYTHONPATH="$PWD/src"
python -B -c 'import flint,sympy; print("python-flint",flint.__version__,"sympy",sympy.__version__)'
bash extra/negative.sh > negative.log
bash extra/optimized.sh > optimized.log
(cd src && exec bash suite.sh) > suite.log 2>&1
grep -E '^((operator|prefix) sha256|PASS suite)' suite.log > observed.txt
diff -u "$root/receipts/expected.txt" observed.txt
tail -1 suite.log | grep -Fx 'PASS suite'
for opt in "" static polar "polar static"; do
  python -B extra/lift.py $opt
  python -B extra/alternate.py $opt
done > variation.log
python -B extra/symbolic.py > symbolic.log
python -B extra/residues.py > residues.log
diff -u "$root/receipts/residues.log" residues.log
python -B extra/figures.py > points.tex
echo "PASS regression checks, 10 fingerprints, variations, residues, symbolic and plot data"
