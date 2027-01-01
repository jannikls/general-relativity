#!/bin/bash
# Offline numerical and symbolic reproduction from the supplied data.
set -eu
cd "$(dirname "$0")"
base=$PWD
py=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLINT_NUM_THREADS=1
"$py" src/verify.py
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp -R src checks shifts.md "$work"
cp evidence/gr_kerr.log "$work"
cd "$work"
export PYTHONPATH="$work/src"
for file in variation extract background static running spectrum screens joint; do
    (cd src && "$py" "$file.py") > "$file.log"
    cmp "$file.log" "$base/evidence/$file.log"
    echo "matched $file"
done
"$py" src/operators.py > op.log
cmp operators.json src/operators.json
cmp op.log "$base/evidence/op.log"
for file in spectral reduction bianchi data; do
    "$py" "checks/$file.py" > "$file.log"
    cmp "$file.log" "$base/evidence/$file.log"
    echo "matched $file"
done
unset PYTHONPATH
"$py" "$base/checks/negative.py" > negative.log
cmp negative.log "$base/evidence/negative.log"
echo "Matched all outputs, 22 optimization refusals and 24 negative tests"
