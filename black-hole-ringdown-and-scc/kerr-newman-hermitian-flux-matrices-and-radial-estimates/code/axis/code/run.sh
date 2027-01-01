#!/bin/sh
set -eu
export TMPDIR="$PWD" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case $(uname -s) in
 Darwin) set -- -I/opt/homebrew/include -L/opt/homebrew/lib ;;
 Linux) ulimit -v 1100000; set -- ;;
esac
for job in exact cover gaps; do
  c++ -std=c++17 -O2 -pthread "$job.cpp" "$@" -lflint -lmpfr -lgmp -o "$job"
  for bits in 256 512; do "./$job" "$bits"; done
done
