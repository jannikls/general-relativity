#!/bin/bash
# Linux, serial execution in a private working directory.
set -euo pipefail
export LC_ALL=C.UTF-8
test -z "${PYTHONOPTIMIZE:-}" || exit 66
unset FLAT STATIC TUNED PAR PYTHONPATH PYTHONHOME
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLINT_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
ulimit -v 1100000
py=$(command -v "${PYTHON:-python3}")
"$py" -B -c 'import sys,sympy,flint
if not __debug__ or sys.version_info[:3] != (3,12,3) or sympy.__version__ != "1.14.0" or flint.__version__ != "0.9.0" or flint.ctx.threads != 1:
    raise SystemExit("Check interpreter, package versions and threads.")'
d=$(mktemp -d)
trap 'cd /; rm -rf -- "$d"; test ! -e "$d"' EXIT
mkdir "$d"/{engine,code,independent}
cp engine/*.{py,txt} "$d/engine/"
cp code/*.py "$d/code/"
cp independent/*.py "$d/independent/"
cd "$d"
for f in engine/*.py code/*.py independent/*.py; do
  for opt in -O -OO; do
    rc=0
    "$py" -B "$opt" "$f" || rc=$?
    test "$rc" = 90
  done
  echo "OPTIMIZATION REJECTED -O -OO $f"
done
(
 cd engine
 while read -r name settings line; do
   echo ">> $name"
   env ${settings//:/ } "$py" -B $line
   echo "exit 0"
 done < jobs.txt
 echo 'REPLAY END'
 "$py" -B -u ../code/exact_growth.py
) >jobs
test "$(grep -c '^exit 0$' jobs)" = 20
echo "a5d5d5c9a6a9b58c23d5193cde6bab5620650b361b9a71d0dc863a0b3e80b8aa  jobs" | sha256sum --quiet -c -
cat jobs
(
 cd code
 for x in spin.py geometry.py tensor.py; do "$py" -B -u "$x"; done
 echo 'CHECK END'
) >supplements
echo "0bb6c010c2cabf5a23c5199cb2305cc38f7f247d91df4888404de0977bbddcdf  supplements" | sha256sum --quiet -c -
cat supplements
for x in curvature polynomials draws; do "$py" -B -u "independent/$x.py"; done
cmp interpolation.txt laurent.txt
echo "3db92146a39562478496c6f6ef56cb7011f352d24607af13cd89d6e29abb9f29  laurent.txt" | sha256sum --quiet -c -
awk '$2!=NR{exit 3}{v+=NF-2}END{if(NR!=428||v!=6388)exit 4; print "MATCHED",NR,"draws",v,"exact values"}' laurent.txt
cat laurent.txt
