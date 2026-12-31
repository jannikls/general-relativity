#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1
flags=""
py="${PYTHON:-python3}"
if [ "$(uname -s)" = Darwin ]; then flags="-I/opt/homebrew/include -L/opt/homebrew/lib"; fi
date -u
c++ -DNDEBUG -O2 -std=c++17 $flags cross.cpp -lflint -lmpfr -lgmp -o cross
for b in 256 512; do
 export BITS=$b
 (cd angular/$b
  "$py" ../../debits.py >debits.txt
  ../../cross "$b" >cross.txt
 )
done
date -u; echo DONE
