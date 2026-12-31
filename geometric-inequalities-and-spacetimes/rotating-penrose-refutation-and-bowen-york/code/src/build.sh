#!/bin/sh
set -eu
set --
if [ "$(uname)" = Darwin ] && command -v brew >/dev/null 2>&1; then
    prefix=$(dirname "$(dirname "$(command -v brew)")")
    set -- "-I$prefix/include" "-L$prefix/lib"
fi
c++ -O3 -std=c++17 -pthread "$@" src/verify.cpp -lflint -lmpfr -lgmp -o verify
