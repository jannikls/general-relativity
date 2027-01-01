#!/bin/sh
# Run in src with CXX, CPPFLAGS and LDFLAGS set for an installed FLINT.
set -eu
export TMPDIR="$PWD" CLANG_MODULE_CACHE_PATH="$PWD/modules"
cxx=${CXX:-c++}
n=${WORKERS:-4}
uname -sm
"$cxx" --version | head -1
"$cxx" -std=c++17 -O3 -pthread ${CPPFLAGS:-} cert.cpp ${LDFLAGS:-} -lflint -o verify
for bits in 256 512; do
  rc=0
  ./verify "$bits" 512 2048 "$n" || rc=$?
  echo "bits=$bits exit=$rc"
  test "$rc" = 0
done
