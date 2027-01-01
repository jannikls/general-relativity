#!/bin/bash
set -euo pipefail
: "${LEAN_PATH:?Set LEAN_PATH to the library path of a built Mathlib environment}"
export LEAN_PATH=".:${LEAN_PATH}"
export lean="${LEAN_EXE:-lean}"
"$lean" --version | grep 'version 4.37.1,'
