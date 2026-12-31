#!/bin/bash
# Run only in an empty remote job directory containing src/.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 PYTHONHASHSEED=0
python --version
python -c 'import sympy,flint;print("SymPy",sympy.__version__,"python-flint",flint.__version__)'
run_job(){
    echo "start $1"
    python -B -u "src/$1.py" >"$1.log"
    echo "pass $1"
}
run_job reduce
run_job flux
run_job horizon
run_job matrix
run_job spin
run_job parity
run_job electric
run_job magnetic
python -B src/make_lean.py >generated.lean
cmp src/Supergravity.lean generated.lean
echo "pass generated Lean comparison"
