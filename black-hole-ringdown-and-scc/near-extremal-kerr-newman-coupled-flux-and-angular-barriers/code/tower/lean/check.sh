#!/bin/bash
set -eu
export LEAN_PATH="$PWD:${LIBRARIES:?Set the dependency search path}"
lean --version
for file; do
  echo "checking $file"
  lean -j2 -o "$file.olean" "$file.lean"
done
