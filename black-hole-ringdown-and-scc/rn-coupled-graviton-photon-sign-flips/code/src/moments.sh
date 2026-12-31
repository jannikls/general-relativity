#!/bin/sh
set -eu
if [ "$(uname)" = Darwin ]; then
 c++ -std=c++17 -O2 -I/opt/homebrew/include -L/opt/homebrew/lib moments.cpp -lflint -o moments
else
 ulimit -v 260000
 g++ -O2 -std=c++17 moments.cpp -lflint -o moments
fi
./moments
