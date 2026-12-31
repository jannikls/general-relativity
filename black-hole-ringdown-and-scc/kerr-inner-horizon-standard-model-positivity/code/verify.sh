#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS >/dev/null; else shasum -a 256 -c SHA256SUMS >/dev/null;fi
echo 'Internal manifest verified'
python3 checks/pins.py
python3 src/verify.py
python3 predecessor/cover.py predecessor | cmp - predecessor/data/cover.csv
for sample in A B C;do (cd "predecessor/cap/$sample" && python3 ../close.py base.log);done
python3 checks/ledger.py predecessor
python3 checks/tables.py | cmp - records/tables.txt
bash checks/rejections.sh
python3 checks/records.py
python3 checks/pdf_values.py "$@"
echo 'Certificate checks complete'
