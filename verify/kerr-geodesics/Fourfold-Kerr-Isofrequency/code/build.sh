#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="$PWD" CLANG_MODULE_CACHE_PATH="$PWD/.modules"
if [ -z "${GMP_PREFIX:-}" ] && [ -f /opt/homebrew/include/gmpxx.h ]; then
    GMP_PREFIX=/opt/homebrew
fi
set --
if [ -n "${GMP_PREFIX:-}" ]; then
    set -- "-I$GMP_PREFIX/include" "-L$GMP_PREFIX/lib"
fi
for name in geodesic bl; do
    "${CXX:-c++}" -std=c++17 -O3 "$@" "$name.cpp" -lgmpxx -lgmp -o "$name"
done
