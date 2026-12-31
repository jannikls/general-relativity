#!/bin/bash
set -eu
pkg=${MATHLIB_PACKAGES:-$MATHLIB_PROJECT/.lake/packages}
export LEAN_PATH="$(printf '%s:' "$pkg"/*/.lake/build/lib/lean)"
lean="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin/lean"
"$lean" --version
"$lean" -j4 "$1"
