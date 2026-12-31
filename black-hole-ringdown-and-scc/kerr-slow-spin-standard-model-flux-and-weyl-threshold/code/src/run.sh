#!/bin/bash
set -euo pipefail
ulimit -c 0
export TMPDIR="$PWD" MALLOC_ARENA_MAX=2
case "$1" in
arm) n=4; cc=(clang++ -I/opt/homebrew/include -L/opt/homebrew/lib); ts=-l;;
linuxA) n=10; ulimit -v 780000; cc=(g++);ts=-v;;
linuxB) n=8; cc=(g++);ts=-v;;
*) exit 2;;
esac
root=$PWD
if [[ $1 == arm ]]; then
 while ! grep -q '^exit 0' result/start.log; do if grep -q '^exit ' result/start.log; then exit 3; fi; sleep 2; done
fi
exec > result/cover.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "$1"; uname -sm; ulimit -a
if [[ $1 == arm ]]; then shasum -a 256 src/*; else sha256sum src/*; fi
for b in 256 512; do
 for j in 4 2 1; do
  for stage in grid angular far ellipse cone exterior cover; do
   echo "$j $b $stage"; date -u
   if [[ $b == 256 ]]; then
    "${cc[@]}" -O3 -std=c++17 -pthread -DJJ="$j" src/"$stage".cpp -lflint -lmpfr -lgmp -o j"$j"/"$stage"
   fi
   while ! grep -qs '^real' result/"$b.$j.nodes"; do
    if grep -q '^exit ' result/start.log; then exit 3; fi
    sleep 3
   done
   (cd j"$j" && /usr/bin/time "$ts" "./$stage" "$b" "$n" 2>"$root/result/$b.$j.$stage.time") > "result/$b.$j.$stage" 2>&1
  done
 done
done
