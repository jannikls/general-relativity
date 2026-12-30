#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" LEAN_NUM_THREADS=2 LEAN_PATH="$PWD:$LEAN_PATH"
sha256sum Tower.lean NHKN.lean mutations.py controls.py second.py lean_check.py
lean --version | grep 'version 4.37.1,'
lean -j2 -o Tower.olean Tower.lean
python3 -Bu controls.py
python3 -Bu second.py
lean -j2 -o NHKN.olean NHKN.lean
python3 -Bu lean_check.py
echo 'PASS both modules'
