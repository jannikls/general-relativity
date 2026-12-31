#!/bin/bash
set -euo pipefail
uname -sm
clang++ --version
flags=()
if [[ "$(uname)" == Darwin ]]; then
  flags=(-I/opt/homebrew/include -L/opt/homebrew/lib -I/opt/homebrew/opt/flint/include -L/opt/homebrew/opt/flint/lib)
  export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1
else
  export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1
fi
export UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1
for mode in release sanitize; do
  opts=(-O3 -DNDEBUG)
  if [[ "$mode" == sanitize ]]; then opts=(-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all); fi
  echo "$mode ${opts[*]}"
  clang "${opts[@]}" "${flags[@]}" code/balls.c -lflint -lmpfr -lgmp -o original
  ./original evidence/minors.txt
  clang++ -std=c++17 -pthread "${opts[@]}" "${flags[@]}" code/check.cpp -lflint -lmpfr -lgmp -o exact
  ./exact
done
