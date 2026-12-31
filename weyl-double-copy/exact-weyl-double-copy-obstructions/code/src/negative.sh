#!/bin/bash
# Remote Linux payload. Check the original before changing the equality.
set -euo pipefail
ulimit -v 1200000
ulimit -c 0
cd src
sha256sum balls.cpp coeffs.h
g++ -std=c++17 -O2 -pthread balls.cpp -lflint -o original
./original > baseline
grep '^PASS' baseline
sed 's/W-P,true/W+P,true/' balls.cpp > wrong.cpp
if cmp -s balls.cpp wrong.cpp; then exit 2; fi
g++ -std=c++17 -O2 -pthread wrong.cpp -lflint -o altered
if ./altered > diagnostics 2>&1; then exit 3; fi
grep -E 'FAIL (256|512) III commutator' diagnostics
echo 'Interval control rejected'
