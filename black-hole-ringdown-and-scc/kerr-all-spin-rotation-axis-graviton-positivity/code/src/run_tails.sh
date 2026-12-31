#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD"
flags=""
if [ "$(uname -s)" = Darwin ]; then flags="-I/opt/homebrew/include -L/opt/homebrew/lib"; fi
ulimit -c 0
c++ -DNDEBUG -O2 -std=c++17 $flags tails.cpp -lflint -lmpfr -lgmp -o tails
for b in 256 512; do ./tails $b >$b/tails.log; done
