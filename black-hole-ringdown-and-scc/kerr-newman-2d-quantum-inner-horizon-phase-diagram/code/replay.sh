#!/bin/bash
set -euo pipefail
base=$PWD
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd cone/src; bash balls.sh) > "$out/balls"
grep -E '^(BRACKET|PASS |absolute bound)' "$out/balls" >"$out/new"
grep -E '^(BRACKET|PASS |absolute bound)' cone/evidence/arm.log >"$out/old"
cmp "$out/new" "$out/old"
(cd phase/src; python3 -O cone.py) | tail -n +2 >"$out/mean"
tail -n +2 phase/evidence/cone-arm.txt >"$out/reference"
cmp "$out/mean" "$out/reference"
cd "$out"
python3 -O "$base/independent/independent.py" >roots
cmp roots "$base/independent/data/roots-arm.txt"
cmp coeffs "$base/independent/data/coeffs"
c++ -std=c++17 -O2 -DNDEBUG "$base/independent/arb.cpp" -o evaluate -lflint -lmpfr -lgmp
./evaluate <coeffs >signs
cmp signs "$base/independent/data/arb.txt"
echo 'Verified both precisions, integer coefficient construction and directed root search.'
