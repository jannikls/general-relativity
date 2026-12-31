#!/bin/bash
set -eu
export PATH="$HOME/.elan/bin:$PATH"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
base=${MATHLIB_PROJECT:-$HOME/mathlib-project}
export LEAN_PATH="$(printf '%s:' "$base"/.lake/packages/*/.lake/build/lib/lean)."
lean --version
git -C "$base"/.lake/packages/mathlib rev-parse HEAD
lean -j4 "$@"
