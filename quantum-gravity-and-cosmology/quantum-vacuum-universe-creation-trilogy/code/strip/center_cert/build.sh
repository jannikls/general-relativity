#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
echo "HOST $(hostname)"
sha256sum tube.cpp build.sh
clang++ --version
grep -E 'define (__FLINT_(VERSION|VERSION_MINOR|VERSION_PATCHLEVEL)|FLINT_VERSION) ' /usr/include/flint/flint.h
for mode in release sanitize; do
 flags=(-O3)
 if [[ $mode == sanitize ]]; then
   flags=(-O2 -g -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv -fno-omit-frame-pointer)
 fi
 echo "START $mode ${flags[*]}"
 clang++ -std=c++17 -march=native -ffp-contract=off -fno-fast-math "${flags[@]}" tube.cpp -lflint -lmpfr -lgmp -o "tube-$mode"
 "./tube-$mode"
 echo "DONE $mode"
done
