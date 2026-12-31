#!/bin/bash
set -euo pipefail
sed 's/(3\*z-1)\*Z\*G/(3*z+1)*Z*G/' src/classA.py > bad_flow.py
! cmp -s src/classA.py bad_flow.py || exit 2
if "$1" -B bad_flow.py > bad.log 2>&1; then exit 2; fi
grep -F 'prove(F+4*z**2' bad.log
grep 'AssertionError:' bad.log
if "$1" -O -B src/replay.py > opt.log 2>&1; then exit 2; fi
grep -F 'Replay requires Python assertions' opt.log
echo 'Both negative controls passed'
