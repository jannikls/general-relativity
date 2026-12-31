#!/bin/bash
# From the package root. Optional CXXFLAGS and LDFLAGS can supply nonstandard library paths.
set -euo pipefail
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
export TMPDIR="$d/"
c++ -O2 -std=c++17 -pthread ${CXXFLAGS:-} src/cert.cpp ${LDFLAGS:-} -lflint -lgmp -lmpfr -o "$d/verify"
for bits in 256 512;do
 echo "RUN$bits"
 "$d/verify" "$bits"
done
