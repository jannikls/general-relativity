#!/bin/bash
# Non-rigorous differential tests on linuxB. All temporary files stay in the job directory.
set -euo pipefail
export TMPDIR="$PWD" MALLOC_ARENA_MAX=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
py=python3
here=$PWD
exec > result/diagnostic.log 2>&1
trap 'echo "exit $?"; date -u' EXIT
date -u; echo "${1:-arm}"
"$py" -B checks/identities.py
"$py" -B checks/chk.py
mkdir -p control
sed 's@c.plus=b/y;@c.plus=b*sqrt(y);@' src/integrate.hpp > control/integrate.hpp
for j in 4 2 1; do
 cd "$here"
 for stage in eval vt vt2 test; do
  g++ -O3 -std=c++17 -pthread -DJJ="$j" -Isrc "checks/$stage.cpp" -lflint -lmpfr -lgmp -o j"$j"/"$stage"
 done
 g++ -O3 -std=c++17 -pthread -DJJ="$j" -Icontrol -Isrc checks/vt2.cpp -lflint -lmpfr -lgmp -o j"$j"/legacy
 cd j"$j"
 ./test
 while ! grep -qs '11616 contour boxes done' ../result/256."$j".far;do sleep 10;done
 ./vt 256 3 3000 | "$py" -B ../checks/angchk.py
 for site in vt2 legacy; do
  echo "site $site"
  ./"$site" 256 3 700 | "$py" -B ../checks/calcchk.py "$j" ./eval
 done
done
