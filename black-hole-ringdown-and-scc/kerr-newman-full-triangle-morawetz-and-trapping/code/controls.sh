#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
for script in *.py strip/*.py triangle/*.py;do
 for flag in -O -OO; do
  if python "$flag" "$script" > diagnostic 2>&1; then exit 1; fi
  grep -q 'Verification requires assertions' diagnostic
 done
 echo "optimization refused by $script"
done
reject(){ if "$@" > diagnostic 2>&1; then exit 1; fi; tail -1 diagnostic; }
mkdir empty
reject python triangle/trees.py empty
grep -q AssertionError diagnostic
cd triangle
cp trial.txt saved
sed '1s/.*/0/' saved >trial.txt
reject python obstruction.py
grep -q AssertionError diagnostic
mv saved trial.txt
cd ../strip
cp legacy.txt saved
head -1 saved >> legacy.txt
reject python coverage.py
grep -q AssertionError diagnostic
mv saved legacy.txt
sed 's/+s\*1e-10/-s*1e-10/' check.cpp > inverted.cpp
c++ -O3 -DNDEBUG -pthread -std=c++17 inverted.cpp -lflint -lmpfr -lgmp -o inverted
reject ./inverted 256 1 base.dat 15 16
grep -q 'check failed: X.pos()' diagnostic
echo 'PASS bad evidence and reversed root padding rejected'
