#!/bin/bash
set -eu
flags=()
if [ "$(uname)" = Darwin ]; then
 flags+=(-I"$(brew --prefix)/include" -I"$(brew --prefix gmp)/include" -I"$(brew --prefix mpfr)/include" -L"$(brew --prefix)/lib")
fi
if [ "$2" = san ];then flags+=(-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
else flags+=(-O3 -DNDEBUG); fi
clang++ -std=c++17 -Isrc "${flags[@]}" "$1" -lflint -lmpfr -lgmp -o "$3"
