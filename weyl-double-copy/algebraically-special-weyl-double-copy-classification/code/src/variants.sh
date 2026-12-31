#!/bin/bash
set -euo pipefail
shasum -a 256 balls.cpp metrics.tsv
# Reuse two worker threads, run the three builds sequentially.
for edit in radical hessian held; do
 case "$edit" in
 radical) rule='s/1444099375/1444099376/' ;;
 hessian) rule='s/2\*f.x\*g.x/3*f.x*g.x/' ;;
 held) rule='s/h-3\*O\*s/h-4*O*s/' ;;
 esac
 sed "$rule" balls.cpp > "$edit.cpp"
 test "$( (diff -U0 balls.cpp "$edit.cpp" || :) | grep -c '^+[^+]')" -eq 1
 "${CXX:-c++}" -O1 -std=c++17 -pthread ${CPPFLAGS:-} ${LDFLAGS:-} "$edit.cpp" -o check -lflint -lmpfr -lgmp
 if ./check > fault 2>&1; then echo "SURVIVED $edit"; exit 1; fi
 grep -q 'ball failed' fault
 echo "REJECTED $edit $rule"
 cat fault; echo
done
