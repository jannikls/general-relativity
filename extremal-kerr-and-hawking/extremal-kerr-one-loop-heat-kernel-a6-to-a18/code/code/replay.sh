#!/bin/bash
# Secondary controls only. Use a disposable numerical directory.
set -euo pipefail
python -c 'if not __debug__: raise SystemExit("Disable optimized Python before verification")'
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
mkdir -p logs replay
cp data/upstream/controls/{hk.cpp,tst.py,fit4.py,z1.py,gls2.py} data/upstream/rows/*.py data/inputs/*.npz replay/
python data/upstream/offset/kt.py > logs/offset-integral.log
python data/upstream/offset/emp.py > logs/offset.log
cmp logs/offset.log data/archive/emp.txt
cd replay
g++ -std=c++17 -O3 hk.cpp -o hk
python tst.py > ../logs/spheres.log
test "$(grep -c 'True' ../logs/spheres.log)" -eq 4
python fit4.py > ../logs/fit4.log
cmp ../logs/fit4.log ../data/archive/fit4.txt
for k in s d p; do python z1.py "$k" > ../logs/z1_"$k".txt; done
cp ../data/upstream/controls/{borel,ens,z4,z2f}.py ../data/archive/coef.json .
python ens.py 6 > ../logs/early_law.log
for k in s d p; do python z4.py "$k" 6 > ../logs/free_"$k".txt; done
