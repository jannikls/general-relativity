#!/bin/bash
set -eu
[ "$(uname)" != Linux ] || ulimit -v 620000
for bits in 256 512; do
  if [ "$bits" = 256 ]; then
    order=54; height=20
  else
    order=76; height=26
  fi
  for c in 0 1; do
    for l in 3 4 5 6 7 8 9 10; do
      if [ "$c" = 0 ] && [ "$l" -gt 8 ]; then break; fi
      "$py" match.py "$bits" "$c" "$l" "$order" "$height" .45
    done
  done
  echo "end sweep $bits"
done
