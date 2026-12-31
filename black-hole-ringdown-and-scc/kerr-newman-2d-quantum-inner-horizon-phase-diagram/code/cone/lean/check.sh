#!/bin/bash
set -eu
deps=${MATHLIB_ROOT:-${MATHLIB_HOME:?point MATHLIB_HOME at a built Mathlib tree}}/.lake/packages
export PATH="$HOME/.elan/bin:$PATH" ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
export LEAN_PATH="$PWD:$deps/../build/lib/lean"
for lib in "$deps"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$lib"; done
lean --version
for name; do
  if [ "$name" = Mutants ]; then lean -j4 Mutants.lean
  else lean -j4 -o "$name.olean" "$name.lean"; fi
done
