#!/usr/bin/env bash
# Execute from a disposable copy of the archive root on Linux.
set -euo pipefail
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c SHA256SUMS
python3 -B src/check.py
python3 -B src/check_extra.py
python3 -B src/exact.py > fresh.log
cmp fresh.log evidence/exact.log
python3 -B tests/independent.py
python3 -B tests/escape_test.py
python3 -B tests/perturb.py
sha256sum --quiet -c SHA256SUMS
echo 'PASS numerical verification'
