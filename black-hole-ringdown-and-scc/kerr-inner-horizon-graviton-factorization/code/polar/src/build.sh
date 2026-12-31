#!/bin/bash
set -eu
opts=(-O3 -DNDEBUG)
if [ "$2" = san ];then opts=(-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer);fi
if [ "$(uname)" = Darwin ];then opts+=(-I"$(brew --prefix)/include" -I"$(brew --prefix gmp)/include" -I"$(brew --prefix mpfr)/include" -L"$(brew --prefix)/lib");fi
clang++ -std=c++17 -Wall -Wextra "${opts[@]}" "src/$1.cpp" -lflint -lmpfr -lgmp -o "$3"
