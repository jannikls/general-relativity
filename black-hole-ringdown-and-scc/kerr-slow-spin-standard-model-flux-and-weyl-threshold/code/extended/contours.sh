#!/bin/bash
set -euo pipefail
for f in landau/complex.cpp landau/path.cpp checks/join.cpp; do
 echo "$f"
 g++ -O3 -std=c++17 -DNDEBUG -pthread "$f" -lflint -lmpfr -lgmp -o probe
 for b in 256 512; do
  echo "bits $b"
  if [[ "$f" = landau/path.cpp ]]; then ./probe "$b" 4 1; else ./probe "$b"; fi
 done
done
