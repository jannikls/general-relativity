#!/usr/bin/env bash
# Run in a disposable copy at the distribution root. Output stays in the copy.
set -euo pipefail
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
label=${1:?choose A, B or C}
case $label in
    A) p=1000003; seed=101; integer=12021; boundary=113; balanced=292999;;
    B) p=1000033; seed=719; integer=72019; boundary=231; balanced=910057;;
    C) ulimit -v 950000;;
    *) exit 2;;
esac
py=${PYTHON:-python3}
mkdir "run-$label"
cp -R code "run-$label/"
cd "run-$label"
cc -O2 ${CPPFLAGS:-} code/neutral.c ${LDFLAGS:-} -lflint -lmpfr -lgmp -o neutral
./neutral > sample.arb
if [[ $label == C ]]; then exit 0; fi
"$py" -B code/character.py >dimensions.txt
cmp dimensions.txt ../logs/dimensions.txt
"$py" -B code/cycles.py >cycles.txt
cmp cycles.txt ../logs/cycles.txt
"$py" -B code/boundary.py "$boundary" >sample.boundary
cmp sample.boundary "../logs/$label.boundary"
c++ -std=c++17 -O3 -DMODULUS="$p" code/probe.cpp -o probe
./probe "$seed" <dimensions.txt >sample.pivots
cc -O2 ${CPPFLAGS:-} code/exactdet.c ${LDFLAGS:-} -lflint -lmpfr -lgmp -o exactdet
"$py" -B code/rational.py sample.pivots "$integer" >sample.det
c++ -O3 -std=c++17 ${CPPFLAGS:-} code/independent.cpp ${LDFLAGS:-} -lflint -lgmpxx -lgmp -lmpfr -o check
./check sample.pivots "$balanced" >balanced.log
grep -E "^(independent|degree18) " balanced.log >sample.balanced
c++ -O2 -std=c++17 ${CPPFLAGS:-} code/symmetric.cpp ${LDFLAGS:-} -lflint -lmpfr -lgmp -o overlap
./overlap >sample.symmetric
cd ..
"$py" -B code/neutral.py "run-$label/sample.symmetric" >"run-$label/sample.centers"
for ext in pivots det balanced; do
    cmp "run-$label/sample.$ext" "logs/$label.$ext"
done
