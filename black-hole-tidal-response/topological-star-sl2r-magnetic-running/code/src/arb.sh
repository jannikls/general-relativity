#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
uname -sm
extra=()
if [[ "$(uname -s)" == Darwin ]]; then
  for x in flint gmp mpfr; do
    extra+=("-I/opt/homebrew/opt/$x/include" "-L/opt/homebrew/opt/$x/lib")
  done
fi
c++ --version | sed -n 1p
c++ -std=c++17 -O2 -Wall -Wextra "${extra[@]}" src/balls.cpp -lflint -lmpfr -lgmp -o balls
./balls
if [[ ${1:-release} == both ]]; then
  bash src/break_data.sh >release-changes.log
  ./balls >release.log
  if [[ $(uname -s) == Darwin ]]; then
    export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1
  else
    extra+=(-no-pie)
    export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1
  fi
  export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
  c++ -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
     -fno-sanitize-recover=all "${extra[@]}" src/balls.cpp -lflint -lmpfr -lgmp -o balls
  ./balls >instrumented.log
  cmp release.log instrumented.log
  bash src/break_data.sh >instrumented-changes.log
  cmp release-changes.log instrumented-changes.log
  echo 'PASS Release and ASan/UBSan agree on both precisions and data changes'
fi
