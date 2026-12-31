#!/bin/sh
set -eu
cd "$(dirname "$0")"
export ELAN_TOOLCHAIN="$(cat lean-toolchain)" LEAN_NUM_THREADS=2
export LEAN_PACKAGES="${LEAN_PACKAGES:-$PWD/.lake/packages}"
python3 -B check.py --remote
