#!/bin/bash
set -euo pipefail
lean --version | grep 'version 4.37.1'
sha256sum Closure.lean
for k in scaleD scaleN topCoefficient specialIff; do
 case "$k" in
 scaleD) edit='s/= 6\*P/= 5*P/';;
 scaleN) edit='s/= P :=/= -P :=/';;
 topCoefficient) edit='s/+4)\*g/+0)*g/';;
 specialIff) edit='s/k = .N/k = .III/';;
 esac
 sed "/^theorem $k /,/^$/ $edit" Closure.lean > bad.lean
 test "$( (diff -U0 Closure.lean bad.lean || :) | grep -c '^+[^+]')" -eq 1
 start=$(grep -n "^theorem $k " bad.lean | cut -d: -f1)
 stop=$(awk -v n=$start 'NR>n && /^$/{print NR;exit}' bad.lean)
 if lean -j2 bad.lean > err 2>&1; then echo "SURVIVED $k"; exit 1; fi
 echo "REJECTED $k $edit"
 awk -F: -v i=$start -v j=$stop '/: error/ && $2>=i && $2<j {print;found=1;exit} END {exit !found}' err
done
