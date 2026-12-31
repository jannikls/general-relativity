#!/bin/bash
# From the package root, with the Python libraries in requirements.txt.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
python3 src/verify.py
python3 checks/compare.py
python3 src/algebra.py
python3 src/independent.py
(cd checks && python3 check.py && python3 sky.py)
