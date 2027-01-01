#!/bin/bash
set -eu
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
if [ -n "${MATHLIB_ROOT:-}" ]; then
  LEAN_PATH=$(cd "$MATHLIB_ROOT" && lake env printenv LEAN_PATH)
  export LEAN_PATH
fi
lean --version
lean -j 3 "$@"
