#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LEAN_NUM_THREADS=2
lean --version | grep 'version 4.37.1,'
lake build Stability
test "$(git -C .lake/packages/mathlib rev-parse HEAD)" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
lake env lean -j2 Stability.lean
lake env leanchecker Stability
echo KERNEL-OK
lake env python3 -Bu check.py
