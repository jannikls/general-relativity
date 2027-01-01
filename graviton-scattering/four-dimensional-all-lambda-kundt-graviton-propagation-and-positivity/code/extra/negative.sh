#!/usr/bin/env bash
set -euo pipefail
base="$PWD/src"
  for mod in geometry check obstruction shock strings; do
    d="$PWD/negative-$mod"
    mkdir "$d"
    cp "$base"/*.py "$d/"
    case $mod in
      geometry) expr='s/==mat(lambda i,j:asP(-int(i==j)),six)/==mat(lambda i,j:asP(int(i==j)),six)/';;
      check) expr='s/-72\*q\*q/-71*q*q/';;
      obstruction) expr='s/72\*q\*\*-4/71*q**-4/';;
      shock) expr='s/24\*(1+5\*q\*q)/23*(1+5*q*q)/';;
      strings) expr='s/Q(2),Q(0),Q(0)/Q(3),Q(0),Q(0)/';;
    esac
    sed "$expr" "$base/$mod.py" > "$d/$mod.py"
    if cmp -s "$base/$mod.py" "$d/$mod.py"; then exit 8; fi
    for level in normal -O -OO; do
      flag=$level
      if [[ $flag == normal ]]; then flag=; fi
      rc=0
      python -B $flag "$d/$mod.py" > "$d/$level.txt" 2>&1 || rc=$?
      echo "$mod $level exit=$rc"
      tail -1 "$d/$level.txt"
      if [[ $level == normal ]]; then
        test "$rc" = 1
        grep -q '^AssertionError' "$d/$level.txt"
      else
        test "$rc" = 1
        grep -q '^Verification requires assertions' "$d/$level.txt"
        if grep -q PASS "$d/$level.txt"; then exit 9; fi
      fi
    done
  done
echo "PASS 15/15"
