#!/bin/bash
# Execute from a copy, preserving reference files.
set -eu
cd "$(dirname "$0")"
export py=$(command -v python3)
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out="$PWD/results"
mkdir -p "$out"
case "$1" in
series)
  cd tower/src
  bash full.sh 256 > "$out/adjoint256.log"
  bash full.sh 512 > "$out/adjoint512.log"
  for c in 0 1; do bash infinity.sh 256 "$c" 3 162 106 .245; done > "$out/alternate.log"
  "$py" defect.py > "$out/defect.log"
  "$py" legacy.py > "$out/legacy.log"
  bash qr.sh > "$out/angular.log"
  bash identity.sh > "$out/radius.log"
  bash deeper.sh > "$out/deeper.log"
  ;;
bounds)
  "$py" independent.py > "$out/independent.log"
  "$py" barrier.py > "$out/barrier.log"
  (cd tower/src
   bash box.sh > "$out/box.log"
   for b in 256 512; do "$py" forms.py "$b"; done > "$out/forms.log")
  cd flux/src
  for c in reconstruct connection direct boundaries; do "$py" "$c.py" > "$out/$c.log"; done
  bash checkthermal.sh > "$out/thermal.log"
  bash nodes.sh > "$out/nodes.log"
  BITS=512 NT=92 xargs -n 4 "$py" modes.py < modes.tsv > "$out/flux-modes.log"
  ;;
flux)
  cd flux/src
  bash qr.sh 2 > "$out/qr.log"
  bash two.sh 2 > "$out/two.log"
  export NT=44
  for L in 3 4 5; do ./qr .005 1.07 "$L" "$((L-1))" 9 6 .72 2; done > "$out/edge.log"
  for pair in '.002 L.69' '.01 L.73' '.005 1.07'; do ./qr $pair 4 4 10 7 .65 2; done > "$out/alt.log"
  "$py" scan.py > "$out/qrscan.log"
  "$py" stress.py > "$out/stress.log"
  c++ -O3 -std=c++17 -fno-strict-aliasing axis.cpp -o axis
  ./axis > "$out/axis.log"
  bash axis_range.sh > /dev/null
  cp axis_range.log "$out/"
  ;;
extended)
  cd tower/src
  for c in modes extra connections extend; do bash "$c.sh" > "$out/tower-$c.log"; done
  ;;
*) echo 'choose series, bounds, flux or extended'; exit 2;;
esac
