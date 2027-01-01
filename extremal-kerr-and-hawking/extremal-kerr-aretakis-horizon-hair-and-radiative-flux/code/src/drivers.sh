#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
cxx=${CXX:-c++}
"$cxx" --version | head -1
probe() {
 status=0
 "$@" > /dev/null 2>diagnostic || status=$?
 echo "$* --> $status $(cat diagnostic)"
 test "$status" -eq 2
}
for mode in debug release; do
 flags="-O0 -g"
 if test "$mode" = release; then flags="-O3 -DNDEBUG"; fi
 for f in evolve march; do
   "$cxx" ${CPPFLAGS:-} -std=c++17 -pthread $flags "$f.cpp" ${LDFLAGS:-} -lgmpxx -lgmp -o "$f-$mode"
 done
 echo "$mode $flags"
 e=./evolve-$mode
 m=./march-$mode
 "$e" 32 2 256 32 1 800 > "e-$mode.res"
 "$m" 32 2 256 1 100 4 > "m-$mode.res"
 grep -q '^800 ' "e-$mode.res"
 grep -q '^100 ' "m-$mode.res"
 cmp e-debug.res "e-$mode.res"
 cmp m-debug.res "m-$mode.res"
 echo "positive controls passed"
 probe "$e" 32 2 256 33 1 800
 probe "$m" 32 2 256 1 100 0
 probe "$e" 32 2 256 16 1 800
 probe "$e" 32 2 256 32 1 -1
 probe "$m" 32 2 256 0 100 4
done
echo 'PASS 10 rejected'
"$cxx" ${CPPFLAGS:-} -O3 -std=c++17 -pthread transfer.cpp ${LDFLAGS:-} -lgmpxx -lgmp -o transfer
./transfer > transfers
"${PYTHON:-python3}" -B pencil.py
