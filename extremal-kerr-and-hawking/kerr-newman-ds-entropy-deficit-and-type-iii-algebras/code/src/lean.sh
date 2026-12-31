#!/bin/bash
set -eu
pkg="${MATHLIB_PACKAGES:?Set MATHLIB_PACKAGES to the directory of built dependencies}"
export LEAN_PATH="$PWD"
for sub in "$pkg"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$sub"; done
exec "${LEAN_BIN:-lean}" -j4 "$@"
