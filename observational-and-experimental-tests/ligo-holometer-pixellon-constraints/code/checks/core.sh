#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export T="$PWD"
python3 src/compare.py
python3 checks/mutate.py
python3 checks/balls.py
python3 checks/limits.py
python3 src/eh.py
python3 src/independent.py
python3 checks/theory.py
python3 checks/secondary.py
python3 checks/sensitivity.py
