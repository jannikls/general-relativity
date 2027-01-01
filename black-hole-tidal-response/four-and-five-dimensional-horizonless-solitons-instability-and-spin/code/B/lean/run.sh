#!/bin/bash
set -eu
base=$MATHLIB_PACKAGES
compiler=$LEAN_BIN
export LEAN_PATH="$PWD"
for dir in "$base"/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$dir"; done
export HOME=$PWD TMPDIR=$PWD
"$compiler" --version | grep 'version 4.37.1'
for f in "$@"; do
  echo "checking $f"
  "$compiler" -j2 -o "$f.olean" "$f.lean"
done
