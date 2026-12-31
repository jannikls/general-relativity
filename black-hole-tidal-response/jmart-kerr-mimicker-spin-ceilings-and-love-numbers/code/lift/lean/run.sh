#!/bin/bash
set -eu
export PATH="$HOME/.elan/bin:$PATH"
ROOT="$PWD"
cd "$MATHLIB_PROJECT"
export LEAN_PATH="$(lake env printenv LEAN_PATH)"
BIN="$(lake env which lean)"
cd "$ROOT"
export HOME="$ROOT"
"$BIN" --version
"$BIN" --version | grep -q 'version 4.37.1,'
timeout 300 "$BIN" -j4 "$1"
