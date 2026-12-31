#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" LC_ALL=C
ulimit -c 0
opts=(-O3 -ffp-contract=off -pthread)
extra=("data/$1.txt"); if test -f "data/$1.inc";then extra+=("data/$1.inc");fi
echo "${EXECUTION_ROLE:?set EXECUTION_ROLE}"; date -u; clang++ --version
if [ "$(uname)" = Darwin ];then
 test "$2" -le 4
 opts+=(-I/opt/homebrew/include -I/opt/homebrew/opt/gmp/include -I/opt/homebrew/opt/mpfr/include -L/opt/homebrew/lib);timing=(-l);shasum -a 256 src/*.hpp src/*.h src/*.inc src/high.sh "src/$3.cpp" "${extra[@]}"
else
 timing=(-v);sha256sum src/*.hpp src/*.h src/*.inc src/high.sh "src/$3.cpp" "${extra[@]}"; export MALLOC_ARENA_MAX=4; ulimit -v 1600000
fi
echo threads "$2"; clang++ -std=c++17 -Wall -Wextra "${opts[@]}" "src/$3.cpp" -lflint -lmpfr -lgmp -o "$1"
for bits in ${4:-256 512};do
 /usr/bin/time "${timing[@]}" "./$1" "$bits" "$2" "$1" || exit 1
 echo PASS "$1" "$bits"
done
date -u
