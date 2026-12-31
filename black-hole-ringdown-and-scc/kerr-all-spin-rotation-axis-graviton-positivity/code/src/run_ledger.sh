#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
date -u
for b in 256 512; do
 echo "$b"
 (cd angular/$b
  export BITS=$b
  test "$(wc -l <gain.txt)" -eq 4575
  time "$py" ../../ledger.py >ledger.txt
  wc -l ledger.txt
 )
done
date -u; echo DONE
