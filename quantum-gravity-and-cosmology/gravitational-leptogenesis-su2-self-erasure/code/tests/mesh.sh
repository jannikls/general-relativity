#!/bin/bash
set -euo pipefail
unset GRADUAL TRACE
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp -R src results "$d/"
cd "$d/src"
export TMPDIR="$PWD"
sed 's/16,42,8/16,48,11/;s/32,46,9/32,52,12/' modes.cpp > other.cpp
diff -u modes.cpp other.cpp || test $? = 1
bash build.sh helical
bash build.sh other
./helical 384 48 11 1 1e-6 0 > helical.txt
GRADUAL=1 ./helical 384 54 13 1 1e-6 0 > decay.txt
./helical 384 50 12 1 1e-3 0 > large.txt
./other 384 > modes.txt
grep -hE 'flint=|^steps |^PASS' *.txt
python3 - <<'PY'
from decimal import Decimal as D,getcontext
from pathlib import Path
import re
getcontext().prec=250
def row(s):
    out=[]
    for val in re.findall(r'\[[^]]+\]|\S+',s):
        if val[0]=='[':
            a,r=val[1:-1].split('+/-')
            x,y=D(a.strip() or 0),D(r)
            out.append((x-y,x+y))
        elif val[0] in '0123456789-+':
            out.append((D(val),D(val)))
    assert all(lo.is_finite() and hi.is_finite() and lo<=hi for lo,hi in out)
    return out
def load(file):
    s=Path(file).read_text()
    assert s.count('validated=1')==2 and s.count('PASS')==2
    data=[]
    for l in s.splitlines():
        if l.startswith(('[','0','1','u ')):data+=row(l)
        if 'sum_amplitude_sq' in l:data+=row(l.split('sum_amplitude_sq')[1])
    return data
for t,n in [('helical',2*(16*11+9)),('decay',2*(22*11+9)),('large',2*(16*11+9)),('modes',2*(13*8+4))]:
    old=sorted(Path('../results').glob('*/'+t+'-*.txt'))
    assert len(old)==(3 if t=='large' else 6)
    cols=[load(p) for p in [t+'.txt',*old]]
    assert all(len(c)==n for c in cols),(t,[len(c) for c in cols])
    for j,c in enumerate(zip(*cols)):
        assert max(lo for lo,hi in c)<=min(hi for lo,hi in c),(t,j,c)
    print(t,len(old),'archived outputs + new mesh, joint intersection in',n,'fields including final conversions')
PY

