#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" LC_ALL=C MALLOC_ARENA_MAX=3
ulimit -c 0
opts=(-O3 -ffp-contract=off -pthread)
hostname; date -u; clang++ --version
if [ "$(uname)" = Darwin ];then
 opts+=(-I/opt/homebrew/include -I/opt/homebrew/opt/gmp/include -I/opt/homebrew/opt/mpfr/include -L/opt/homebrew/lib)
 timing=(-l)
else
 ulimit -v 1830000
 timing=(-v)
fi
find src data* -type f -print 2>/dev/null | sort | xargs shasum -a 256
echo threads "$3"
clang++ -std=c++17 "${opts[@]}" "src/$2.cpp" -lflint -lmpfr -lgmp -o run
case "$1" in *-A) list=256;; *-B) list=512;; *) list="256 512";; esac
for bits in $list;do
 args=("$1")
 /usr/bin/time "${timing[@]}" ./run "$bits" "$3" "${args[@]}" 2>"r$bits" || { cat "r$bits";exit 1; }
 cat "r$bits";echo END "$1" "$bits"
done
date -u
