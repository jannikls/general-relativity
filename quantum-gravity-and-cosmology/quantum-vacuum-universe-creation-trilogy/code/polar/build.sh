#!/bin/sh
set -eu
extra_paths=""
case "$(uname)" in Darwin) extra_paths="-isystem $(brew --prefix)/include -L$(brew --prefix)/lib" ;; esac
for mode in release checked; do
  extra='-O2'
  if [ "$mode" = checked ]; then
    extra='-O1 -fsanitize=address,undefined -ftrapv -fno-sanitize-recover=all -fno-omit-frame-pointer'
  fi
  clang++ -std=c++20 -ffp-contract=off -Wall -Wextra -Werror -Iinclude $extra_paths $extra "$1.cpp" -o "$2-$mode" -lflint -lgmpxx -lgmp -lmpfr -lm
done
