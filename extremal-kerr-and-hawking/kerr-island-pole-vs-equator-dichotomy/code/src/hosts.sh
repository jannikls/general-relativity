#!/bin/sh
set -eu
mkdir -p results
for prog in point response transfer; do
 (cd src && sh build.sh "$prog")
done
for bits in 256 512; do
 src/point "$bits" 3 < evidence/points.txt > "results/point.$bits"
 src/response "$bits" 3 < evidence/sources.txt > "results/response.$bits"
 cat evidence/rates.txt evidence/sources.txt | src/transfer "$bits" 3 > "results/transfer.$bits"
 cmp "results/point.$bits" evidence/darwin.point.512
 cmp "results/transfer.$bits" evidence/darwin.transfer.512
 python3 -B - "$bits" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0,'src')
# Use the interval comparison functions without rechecking the copy's inventory.
from decimal import Decimal as D,getcontext
getcontext().prec=100
def iv(s):
    if s.endswith(']e-12'):
        a,b=s[1:-5].split(',')
        return D(a)*D('1e-12'),D(b)*D('1e-12')
    a,r=s[1:-1].split(' +/- ')
    return D(a)-D(r),D(a)+D(r)
def read(p):return [r.split('\t') for r in Path(p).read_text().splitlines()]
x,y=read('results/response.'+sys.argv[1]),read('evidence/darwin.response.512')
assert len(x)==len(y)==97
for a,b in zip(x,y):
    assert a[0]==b[0] and len(a)==len(b)
    for u,v in zip(a[1:],b[1:]):
        if u!=v:
            l,r=iv(u.removeprefix('cap_deg '));m,n=iv(v.removeprefix('cap_deg '))
            assert l<=n and m<=r
print('97 angular rows agree')
PY
done
