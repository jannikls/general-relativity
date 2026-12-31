#!/bin/bash
# Run in a temporary directory containing Proof.lean and mutate.py.
set -euo pipefail
version=$(lean --version)
echo "$version"
[[ $version == *"version 4.37.1,"* ]]
sha256sum Proof.lean
lean -j4 Proof.lean
python3 -B mutate.py
for f in Bad*.lean; do
  sha256sum "$f"
  if lean -j4 "$f" > bad.log 2>&1; then echo "mutation survived"; exit 1; fi
  grep -m1 -A6 'error:' bad.log
  echo "REJECTED $f"
done
echo PASS
