#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
P=${P:-python3}
"$P" --version
for bits in 256 512; do
 for name in balls branch mode; do "$P" -B A/src/$name.py "$bits"; done
done
for name in bolts witness break_fields; do "$P" -B B/src/$name.py; done
"$P" -B independent/field_balls.py
"$P" -B independent/radial.py 448
