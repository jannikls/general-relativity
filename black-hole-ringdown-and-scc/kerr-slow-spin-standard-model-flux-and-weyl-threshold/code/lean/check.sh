#!/bin/bash
set -euo pipefail
export LEAN_PATH="${LEAN_PATH:?set the Mathlib search path}:$PWD"
lean --version | grep 'version 4.37.1,' > replay
for f in SMProfile Derivation; do
  lean -j4 -o "$f.olean" "$f.lean" >> replay 2>&1
done
echo 'positive modules checked' >> replay
rc=0
lean -j4 Mutations.lean >> replay 2>&1 || rc=$?
test "$rc" = 1
echo "mutation exit $rc" >> replay
rc=0
lean -j4 Extra.lean > neg 2>&1 || rc=$?
test "$rc" = 1
python3 -B leanlog.py
