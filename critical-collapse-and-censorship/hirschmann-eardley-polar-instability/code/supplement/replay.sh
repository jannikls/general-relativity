#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -c 'import sys; sys.exit(0 if __debug__ else "Disable Python optimization")'
mkdir -p axial/.tmp polar/.build logs
export TMPDIR="$PWD/axial/.tmp" CLANG_MODULE_CACHE_PATH="$PWD/axial/.tmp/modules"
compile() {
    src="$1"; dst="$2"
    set -- -std=c++20 -O3 -ftrapv -pthread -Iinclude
    if [ "$(uname)" = Darwin ]; then
        for p in flint gmp mpfr; do
            prefix="$(brew --prefix "$p")"
            set -- "$@" "-I$prefix/include" "-L$prefix/lib"
        done
    fi
    "${CXX:-c++}" "$@" "$src" -o "$dst" -lflint -lmpfr -lgmp
}
case "${1:-all}" in
  backgrounds)
    cmp axial/he/background_root.txt polar/background_root.txt
    (cd axial/he; python3 -u certify_run.py background)
    (cd axial; python3 -u fluid/prove.py radiation)
    ;;
  polar)
    compile polar/he_polar_cert.cpp polar/.build/cert
    cd polar
    python3 -u background.py
    for degree in 2 1; do
        .build/cert "$degree"
    done
    python3 -u second_gauge.py 2 1
    cmp weyl.tsv ../reference/weyl.tsv
    ;;
  axial)
    compile axial/css_cert.cpp axial/.tmp/cert
    cd axial
    (cd he; python3 -u export.py)
    python3 -u fluid/export.py
    python3 -u profiles.py he fl
    .tmp/cert >../logs/signs.log
    cat ../logs/signs.log
    cmp ../logs/signs.log ../reference/symmetry.log
    ;;
  symbolic)
    cd axial
    python3 -u css_covariant.py
    cmp axial.txt ../reference/axial.txt
    python3 -u check_reduction.py
    ;;
  independent)
    cd covariant
    python3 -u raw4.py
    python3 -u gauge_test.py
    python3 -u scale.py
    python3 -u evolution.py
    python3 -u -c 'from interval import *; ctx.prec=310; certify(224)'
    ;;
  pulse)
    cd polar
    python3 -u he_polar_evolve.py
    ;;
  all)
    for step in backgrounds polar axial symbolic independent pulse; do
        echo "Running $step"
        sh replay.sh "$step" >"logs/$step.log"
        tail -n 3 "logs/$step.log"
    done
    python3 check.py
    ;;
  *) exit 2 ;;
esac
