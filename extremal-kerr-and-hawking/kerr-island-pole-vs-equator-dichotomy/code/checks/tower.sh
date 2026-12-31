set -eu
# Requires the dependencies in requirements.txt
c++ -O3 -std=c++17 -pthread src/modes.cpp -o modes
for L in 14 18; do
  awk -v L="$L" '{print $1,1,L,L-2,"tower"}' checks/weyl.txt | ./modes 3 > tower
  python - "$L" <<'PY'
from decimal import Decimal as D,getcontext
from collections import defaultdict
from pathlib import Path
import sys
getcontext().prec=100
v=defaultdict(list)
for row in open('tower'):
    _,a,h,l,L,n,*m=row.split()
    assert h=='1' and L==sys.argv[1]
    v[round(D(a),6)].append(list(map(D,m[6:23])))
assert len(v)==9 and all(len(w)==1+int(L) for w in v.values())
with open('weyl.txt','w') as stream:
    for x,w in sorted(v.items()):
        print(x,*map(sum,zip(*w)),file=stream)
print('fresh alternative negative-weight calculation, max l',int(L)+.5,'panel order',n)
PY
  python -u checks/bounds.py > out
  tail -1 out
done
