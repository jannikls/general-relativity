#!/bin/bash
# Check the unmodified package, then regenerate the numerical products in isolation.
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v 990000
sha256sum -c SHA256SUMS
python -I -B src/verify.py sealed cert
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
export TMPDIR="$d"
cp -R cert "$d/"
cp src/* "$d/"
python -OO -B src/independent.py
for opt in "" -O -OO; do
  (
    cd "$d/cert"
    rm -f summary.json modes.csv crossings.svg
    python -B $opt ../analyze.py > ../analysis.txt
    python -B $opt ../figure.py
    python -I -B $opt ../verify.py replay "$PWD"
    for f in modes.csv summary.json crossings.svg; do cmp "$f" "$base/cert/$f"; done
    printf 'Products identical (%s)\n' "${opt:-standard}"
    printf ' ' >> beam.json
    if python -B $opt ../analyze.py > ../negative.txt 2>&1; then exit 1; fi
    grep -Fq 'Verification rejected beam.json' ../negative.txt
    cp "$base/cert/beam.json" .
  )
done
cd "$d"
g++ -O3 -march=native -ffp-contract=off -fPIC -c curv.cpp -o curv.o
ld -shared curv.o -L/usr/lib/gcc/x86_64-linux-gnu/13 -lgcc -lstdc++ -lm -lc -o curv.so
python -OO -B interval.py
echo 'PASS exact inventory, products, rejection tests and finite inclusions'
