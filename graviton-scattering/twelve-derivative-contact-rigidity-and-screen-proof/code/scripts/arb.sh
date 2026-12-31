#!/bin/bash
set -euo pipefail
lib=()
case $(uname -s) in
Darwin) for x in /opt/homebrew /opt/homebrew/opt/{gmp,flint,mpfr};do lib+=(-I"$x/include" -L"$x/lib");done; cc=clang;;
Linux) cc=gcc;;
esac
uname -sm
"$cc" --version | head -1
export ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
for mode in release sanitize;do
  flags=(-O3 -DNDEBUG)
  if [[ "$mode" == sanitize ]];then
    flags=(-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
    if [[ "$cc" == gcc ]];then flags+=(-no-pie);fi
  fi
  echo "$mode target C ${flags[*]}"
  "$cc" "${flags[@]}" "${lib[@]}" code/arb.c -o targetarb -lflint -lmpfr -lgmp
  ./targetarb evidence/minors.txt > received
  grep PASS received
  case $(uname -s) in
    Darwin) tail -n +2 evidence/arb_arm.log > baseline;;
    Linux) tail -n +2 evidence/arb_x86.log > baseline;;
  esac
  cmp received baseline
  echo "$mode independent C++17"
  cxx=g++; if [[ "$cc" == clang ]];then cxx=clang++;fi
  "$cxx" -std=c++17 "${flags[@]}" "${lib[@]}" scripts/determinants.cpp -o external -lflint -lmpfr -lgmpxx -lgmp
  ./external
done
