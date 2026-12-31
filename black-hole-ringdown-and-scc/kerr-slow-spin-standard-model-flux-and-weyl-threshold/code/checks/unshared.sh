#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD"
ulimit -c 0
exec > result/unshared.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "${1:-arm}"
shasum -a 256 checks/unshared/*
for j in 4 2 1;do
 clang++ -O3 -std=c++17 -pthread -DJJ="$j" -Isrc -I/opt/homebrew/include -L/opt/homebrew/lib checks/unshared/cover.cpp -lflint -lmpfr -lgmp -o j"$j"/standard
 (
 cd j"$j"
 late=1
 if [[ $j = 4 ]];then late=2;fi
 for r in '4 0 0' '4 0 100' '2 0 200' "$late 0 1600" "$late 0 3500" '2 1 0' '2 1 100' '2 1 520';do
  read -r n chart l <<< "$r"
  ./standard 256 4 "$n" "$chart" 0 1 "$l" "$((l+1))"
 done
 )
done
