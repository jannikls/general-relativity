#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export ASAN_OPTIONS=halt_on_error=1:abort_on_error=1
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
ulimit -c 0
extra=()
if [ "$(uname -s)" = Darwin ]; then
 extra=(-I/opt/homebrew/include -L/opt/homebrew/lib)
else
 export ASAN_OPTIONS="$ASAN_OPTIONS:detect_leaks=1"
fi
hostname
uname -sm
clang++ --version
for mode in release sanitize; do
 if [ "$mode" = release ]; then
   flags=(-O3 -DNDEBUG)
 else
   flags=(-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv)
 fi
 echo "BUILD $mode ${flags[*]}"
 clang++ -std=c++17 -Wall -Wextra "${flags[@]}" "${extra[@]}" src/main.cpp -lflint -lmpfr -lgmp -o run
 for bits in 256 512; do
   echo "RUN $mode $bits"
   ./run "$bits"
 done
done
