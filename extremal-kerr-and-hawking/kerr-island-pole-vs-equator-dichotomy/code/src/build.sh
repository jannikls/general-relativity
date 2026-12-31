#!/bin/sh
set -eu
# Compile in a working copy with FLINT headers and libraries on the search path.
if [ "$(uname)" = Darwin ] && command -v brew >/dev/null; then
 prefix=$(brew --prefix)
 set -- "$1" "-I$prefix/include" "-L$prefix/lib"
fi
name=$1
shift
c++ -O3 -std=c++17 -pthread "$@" "$name.cpp" -o "$name" -lflint -lmpfr -lgmp
