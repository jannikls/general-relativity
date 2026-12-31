#!/usr/bin/env bash
set -euo pipefail
export LEAN_PATH="$PWD:$LEAN_PATH"
lean --version | grep 'version 4.37.1,'
 for name in jet_2_grav jet_2_em jet_3_grav jet_3_em; do
  awk -v t="$name" '$1=="theorem"{active=($2==t)} active && !hit && sub(/\(-[46]\)\*/, "(-8)*"){hit=1} {print} END{if(!hit) exit 3}' Resonance.lean > Bad.lean
  if lean -j2 Bad.lean > bad.txt 2>&1; then exit 6; fi
  cat bad.txt
  grep -q 'unsolved goals' bad.txt
  echo "EXTRA REJECT $name"
 done
