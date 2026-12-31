#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
python3 -B src/compare_rates.py
python3 -B src/assembly.py
python3 -B src/rational.py logs/{arm,linuxA,linuxB}/{256,512}
python3 -B checks/ledger.py logs/{arm,linuxA,linuxB}/{256,512}
tmp=$(mktemp)
trap 'rm -f -- "$tmp"' EXIT
python3 -B checks/witness.py > "$tmp"
cmp data/witness.csv "$tmp"
python3 -B checks/tables.py
echo ROWS_OK
