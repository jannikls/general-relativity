#!/bin/bash
# Execute from a disposable copy of the archive.
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
py=${py:-python3}
"$py" -B src/fetch.py
mkdir -p out
"$py" -B src/arb.py regenerated
cmp results/arb_reference.json out/arb_regenerated.json
"$py" -B src/window.py
for batch in first second third; do "$py" -B src/infer.py "$batch"; done
"$py" -B src/refine.py
cp out/*.jsonl out/*_fit.json results/
"$py" -B src/collect.py
"$py" -B src/check.py
"$py" -B src/cross.py
