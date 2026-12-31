#!/bin/sh
set -eu
if [ "$(uname)" = Darwin ]; then
 c++ -std=c++17 -O3 -I/opt/homebrew/include -L/opt/homebrew/lib edges.cpp -lflint -o edges
else
 ulimit -v 900000
 g++ -O3 -std=c++17 edges.cpp -lflint -o edges
fi
for arg in '0.93 34 6 4' '0.96 28 5 4' '0.992 18 5 1'; do
 set -- $arg
 ./edges "$@" 256 0 >raw/edge-$1.log
done
