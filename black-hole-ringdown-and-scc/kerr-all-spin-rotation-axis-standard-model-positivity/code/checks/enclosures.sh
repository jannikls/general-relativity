#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
dir=$(mktemp -d)
trap 'rm -rf -- "$dir"' EXIT
python3 -B checks/tail.py
python3 -B checks/gravity.py
python3 -B checks/angular.py logs/arm/512
python3 -B checks/angular.py logs/linuxA/256
python3 -B checks/debits.py logs/arm/512
python3 -B checks/envelope.py "$dir/adverse"
python3 -B checks/debits.py "$dir/adverse"
echo ENCLOSURES_OK
