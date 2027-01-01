#!/usr/bin/env bash
set -euo pipefail
lean=$LEAN_BIN
"$lean" --version | grep 'version 4.37.1,'
for unit in "$@"; do
  echo "Checking $unit"
  "$lean" -j2 -M 7000 -o "$unit.olean" "$unit.lean"
  "$(dirname "$lean")/leanchecker" "$unit"
  echo "kernel replay passed $unit"
done
