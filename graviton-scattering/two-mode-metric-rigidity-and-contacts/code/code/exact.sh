#!/usr/bin/env bash
# Run only in a scratch copy. Rebuild exact logs and generated Lean proofs.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
mkdir -p lean logs
python3 -c 'import sys,sympy,flint;print(sys.version);print("sympy",sympy.__version__,"python-flint",flint.__version__)' > logs/environment.txt
for test in chiral count visibility plane taub; do
    echo "$test"
    python3 "code/$test.py" > "logs/$test.txt"
done
python3 code/lean_rows.py >logs/selected.txt
python3 code/lean_rank.py
python3 code/minors.py
