#!/bin/bash
set -euo pipefail
py=${PYTHON:-python3}
label=$1
case "$label" in runA|runB|runC) ;; *) exit 2;; esac
out=$2
mkdir -p "$out"
 for g in fields dimensions observer scattering; do
   { echo "$label"; "$py" -c 'import sys,flint;print(sys.version,flint.__version__)'; } > "$out/$g-$label.txt"
 done
 for b in 256 512; do
   for g in fields dimensions observer scattering; do echo "bits=$b" >> "$out/$g-$label.txt"; done
   "$py" replay.py "$b" >> "$out/fields-$label.txt"
   "$py" dimensions.py "$b" >> "$out/dimensions-$label.txt"
   "$py" observer.py "$b" >> "$out/observer-$label.txt"
   for r in 56 71; do
     "$py" modes.py "$b" "$r" | tee -a "$out/fields-$label.txt" >> "$out/scattering-$label.txt"
   done
   "$py" band.py "$b" 56 >> "$out/scattering-$label.txt"
   echo "$b done"
 done
