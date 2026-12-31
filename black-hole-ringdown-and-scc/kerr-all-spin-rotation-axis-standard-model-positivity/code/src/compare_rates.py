"""Compare the active spin-two contour rates on the six archived spin-two grids."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from pathlib import Path
from fractions import Fraction
def table(f):
    ls=f.read_text().splitlines()
    assert len(ls)==3095
    rows=[l.split() for l in ls[1:]]
    return ls[0],[(i,j,k,Fraction(x),h) for i,j,k,x,h,_ in rows]
for name in ['rates.txt','ratesb.txt']:
    t,a=table(Path('data/gravity')/name)
    found=set(Path('data/replay').glob('*/*/'+name))
    required={Path('data/replay')/h/b/name for h in ('arm','linuxA','linuxB') for b in ('256','512')}
    if found!=required: raise SystemExit(f"Wrong replay set for {name}")
    for p in sorted(found):
        g,b=table(p)
        assert t==g
        diffs=[]
        for (i,j,k,x,h),(u,v,w,y,m) in zip(a,b):
            assert (i,j,k)==(u,v,w)
            assert (x==99)==(y==99)
            if x!=y and (i!='0' or name=='rates.txt'):
                diffs.append((i,j,k,x,y))
        effective=[r for r in diffs if max(r[-2:])>0]
        print(p,'different outside disabled strip',len(diffs),'affecting positive rates',len(effective),flush=True)
        for r in effective:print(r)
        if effective: raise SystemExit(f"Positive rate mismatch in {p}")
print('COMPARED')
