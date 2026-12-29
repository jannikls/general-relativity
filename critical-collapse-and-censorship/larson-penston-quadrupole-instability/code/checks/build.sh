#!/bin/sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
if [ "$(uname)" = Darwin ]; then
    prefix=$(brew --prefix gmp)
    set -- "-I$prefix/include" "-L$prefix/lib" "$@"
fi
c++ -std=c++17 -O2 "$@" -lgmpxx -lgmp
