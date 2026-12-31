#!/bin/bash
set -eu
export PATH="$HOME/.elan/bin:$PATH"
export LEAN_PATH="."
for d in "${MATHLIB_PACKAGES:-$HOME/lean-builds/libgrproof-v5/.lake/packages}"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$d"; done
lean --version | grep 'version 4.37.1,'
lean -j2 "$@"
