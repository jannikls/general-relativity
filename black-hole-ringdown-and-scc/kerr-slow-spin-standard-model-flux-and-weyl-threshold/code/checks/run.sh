#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" MALLOC_ARENA_MAX=2
ulimit -c 0
case "$1" in
arm) cc=(clang++ -I/opt/homebrew/include -L/opt/homebrew/lib);;
linuxA) ulimit -v 480000; cc=(g++);;
linuxB) cc=(g++);;
*) exit 2;;
esac
if [[ $1 != linuxB ]];then
 while ! grep -qs '^exit 0' result/landau.log; do if grep -qs '^exit ' result/landau.log; then exit 3; fi; sleep 4; done
fi
exec > result/extra.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "${1:-arm}"
for f in extra join; do
 "${cc[@]}" -O3 -std=c++17 -pthread checks/$f.cpp -lflint -lmpfr -lgmp -o "$f"
 for b in 256 512;do "./$f" "$b" > "result/$b.$f"; done
done
