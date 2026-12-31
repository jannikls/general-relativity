#!/bin/sh
set -eu
mkdir -p raw
if [ "$(uname)" = Darwin ]; then
 c++ -std=c++17 -O3 -I/opt/homebrew/include -L/opt/homebrew/lib panels.cpp -lflint -o panels
else
 ulimit -v 900000
 g++ -O3 -std=c++17 panels.cpp -lflint -o panels
fi
