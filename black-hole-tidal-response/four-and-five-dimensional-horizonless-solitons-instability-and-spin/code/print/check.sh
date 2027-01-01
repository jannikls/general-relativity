#!/usr/bin/env bash
set -eu
P=${P:-python3}
for f in print/values.py print/formulas.py print/inventory.py; do
 for mode in -O -OO; do
  rc=0; "$P" -B "$mode" "$f" >refusal.txt 2>&1 || rc=$?
  test "$rc" = 1
  grep -q '^RuntimeError: verification requires assertions enabled' refusal.txt
  echo "GUARD $f $mode"
 done
 "$P" -B "$f" "$1"
done
