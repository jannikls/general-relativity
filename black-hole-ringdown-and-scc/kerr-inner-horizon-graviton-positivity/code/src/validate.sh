#!/bin/bash
# Run in a disposable copy. Negative tests temporarily edit its two CSV files.
set -euo pipefail
export PYTHONPATH="$PWD/src" PYTHONDONTWRITEBYTECODE=1
for script in controls/budget src/verify src/report src/negative src/figure controls/attacks;do
  python3 -Bu "$script.py"
done
if test -f logs/repeat.log;then python3 -B src/cross.py;fi
