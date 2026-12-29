#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
verify() {
    python3 -B -c 'import sys, flint, numpy, scipy, sympy, mpmath; print(sys.version, "FLINT",flint.__FLINT_VERSION__, "packages", *(m.__version__ for m in (flint,numpy,scipy,sympy,mpmath)))'
    sh build.sh
    for task in hunt_triple certify recertify sensitivity conventions cusp higher trace scan folds validate verify_4orbits checks report; do
        echo "Running $task"
        python3 -B -u "$task.py"
    done
    echo "Verification complete"
}
trap 'cat verification.log >&2' 0
verify > verification.log 2>&1
trap - 0
cat verification.log
