#!/bin/bash
set -eu
flags=()
if [ "$(uname)" = Darwin ]; then flags=(-I/opt/homebrew/include -L/opt/homebrew/lib); fi
c++ -O3 -std=c++17 -pthread "${flags[@]}" "$1.cpp" -o "$1" -lflint -lmpfr -lgmp
