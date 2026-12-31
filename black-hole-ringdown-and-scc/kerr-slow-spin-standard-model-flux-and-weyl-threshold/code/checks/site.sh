#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" MALLOC_ARENA_MAX=2
ulimit -c 0
case "$1" in
arm) cc=(clang++ -I/opt/homebrew/include -L/opt/homebrew/lib);;
linuxA) ulimit -v 350000; cc=(g++);;
linuxB) cc=(g++);;
*) exit 2;;
esac
bits=${2:-"256 512"}
for j in 4 2 1;do
 "${cc[@]}" -O2 -std=c++17 -pthread -Isrc -DJJ="$j" checks/site.cpp -lflint -lmpfr -lgmp -o j"$j"/site
 for b in $bits;do
  (cd j"$j" && ./site "$b" 1) > "result/$b.$j.site"
 done
done
