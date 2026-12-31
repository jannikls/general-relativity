#!/bin/bash
set -euo pipefail
ulimit -c 0
export TMPDIR="$PWD" MALLOC_ARENA_MAX=2
case "$1" in
arm) n=4; cc=(clang++ -I/opt/homebrew/include -L/opt/homebrew/lib);;
linuxA) n=14; ulimit -v 2050000; cc=(g++);;
linuxB) n=8; cc=(g++);;
*) exit 2;;
esac
mkdir result
exec > result/start.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "$1"; uname -sm; "${cc[0]}" --version; ulimit -a
for j in 4 2 1; do
 mkdir "j$j"
 "${cc[@]}" -O3 -std=c++17 -pthread -DJJ="$j" src/nodes.cpp -lflint -lmpfr -lgmp -o j$j/nodes
done
for b in 256 512; do
 for j in 4 2 1; do
  echo "nodes $b $j"; date -u
  (cd j$j && time ./nodes "$b" "$n") > "result/$b.$j.nodes" 2>&1
 done
done
