#!/bin/bash
set -euo pipefail
ulimit -c 0
export TMPDIR="$PWD" MALLOC_ARENA_MAX=2
case "$1" in
arm) n=4; cc=(clang++ -I/opt/homebrew/include -L/opt/homebrew/lib); ts=-l;;
linuxA) n=10; ulimit -v 680000; cc=(g++);ts=-v;;
linuxB) n=8; cc=(g++);ts=-v;;
*) exit 2;;
esac
if [[ $1 == arm ]]; then
 while ! grep -qs '^exit 0' result/cover.log; do if grep -qs '^exit ' result/cover.log; then exit 3; fi; sleep 2; done
fi
exec > result/landau.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "$1"; uname -sm; ulimit -a
if [[ $1 == arm ]]; then shasum -a 256 landau/*.{hpp,cpp}; else sha256sum landau/*.{hpp,cpp}; fi
for f in sum complex path;do
 "${cc[@]}" -O3 -std=c++17 -pthread landau/"$f".cpp -lflint -lmpfr -lgmp -o "l_$f"
done
for b in 256 512;do
 for f in complex path sum;do
  echo "$f $b"; date -u
  args=("$b" "$n" 1)
  if [[ $f == complex ]];then args=("$b");fi
  if [[ $f == sum ]];then args=("$b" "$n" 1 4 2 0);fi
  /usr/bin/time "$ts" "./l_$f" "${args[@]}" > "result/$b.$f" 2> "result/$b.$f.time"
 done
done
