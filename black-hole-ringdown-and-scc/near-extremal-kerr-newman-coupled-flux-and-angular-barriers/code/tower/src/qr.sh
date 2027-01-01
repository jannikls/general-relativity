#!/bin/bash
set -eu
[ "$(uname)" != Linux ] || ulimit -v 620000
c++ -O3 -std=c++17 -fno-strict-aliasing -pthread qrtest.cpp -o qrtest
echo "case cutoff order cap outer inner ratio-1 form-defect"
for k in 0 1; do
    for n in 40 56 72 88; do
        NT=$n CAP=10 ./qrtest "$k" 3 3
        NT=$n CAP=.45 ./qrtest "$k" 3 3
    done
    NT=72 CAP=.29 ./qrtest "$k" 3 12
done
NT=64 CAP=.29 ./qrtest 2 3 5
