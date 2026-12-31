#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
python3 -B src/verify.py
python3 -B src/monotone.py
python3 -B src/breaker.py
python3 -B faults.py --strict
python3 -B certify.py
python3 -B survey_check.py
python3 -B checks.py
