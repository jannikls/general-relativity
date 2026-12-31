#!/bin/bash
set -eu
export PATH="$HOME/.elan/bin:$PATH" ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
: "${LEAN_PATH:?Supply the Mathlib and dependency search path for Lean 4.37.1}"
lean --version
lean RN.lean
