#!/bin/bash
# Run from the distribution. Supply a new directory outside the package.
set -euo pipefail
test "$#" = 1
mkdir -- "$1"
dest=$(cd "$1" && pwd)
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
python -I -B src/verify.py sealed cert
cp src/* "$dest/"
cp cert/lean.json cert/axioms.log cert/errors.log "$dest/"
cd "$dest"
export TMPDIR="$dest" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v 990000
g++ -O3 -march=native -ffp-contract=off -fPIC -c curv.cpp -o curv.o
ld -shared curv.o -L/usr/lib/gcc/x86_64-linux-gnu/13 -lgcc -lstdc++ -lm -lc -o curv.so
python carter.py
python beam.py 61 120
python rays.py
for p in 256 512; do python balls.py "$p"; python poles.py "$p"; done
for s in grid repeat analytic allm; do python survey.py "$s"; done
python stress.py
python observable.py
python extreme.py 44 19 .78 sharp 1
python extreme.py 43 18 .69 check 1
python extreme.py 47 20 .82 final99 1
python extreme.py 49 20 .90 verify99 0
python extreme.py 47 21 .72 tight 0
python extreme.py 48 21 .76 tighter 0
python analyze.py
python figure.py
python -I -B verify.py replay "$PWD"
