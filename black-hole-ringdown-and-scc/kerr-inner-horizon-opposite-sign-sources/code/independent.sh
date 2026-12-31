#!/bin/bash
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
mkdir -p logs
compile() { clang++ -O3 -std=c++17 "$1" -lflint -lmpfr -lgmp -o "$tmp/solve"; }
python3 -B src/symbolic.py > logs/symbolic.log
python3 -B mathcheck.py > logs/mathcheck.log
python3 -B qualitative.py > logs/qualitative.log
python3 -B numerical.py > logs/numerical.log
python3 -B tails.py > logs/tails.log
python3 -B survey.py tail > logs/survey-tail.log
for item in guards softcheck; do compile "$item.cpp"; "$tmp/solve" > "logs/$item.log"; done
compile independent.cpp
"$tmp/solve" 4 0.8 0.94921177946 0.94921177955 > logs/alternate.log
"$tmp/solve" 4 0.949211779496 0.949211779478 0.949211779445 0.949211779433 0.949211779425 > logs/alt-left.log
"$tmp/solve" 4 0.949211779421 0.949211779514 0.949211779532 0.949211779565 0.949211779577 0.949211779585 0.949211779589 0.9492117795055 0.9492117795065 > logs/alt-right.log
python3 -B survey.py compact > "$tmp/survey.cpp"
clang++ -O3 -std=c++17 -I. "$tmp/survey.cpp" -lflint -lmpfr -lgmp -o "$tmp/solve"
"$tmp/solve" 4 0.900 0.940 0.949 0.950 0.960 0.990 > logs/survey.log
