"""Cross-host control comparisons and independent tests of the assembled certificate."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as F
import csv,math
from assemble import lines,rates
hosts=['A','B','C']
runs=[Path('logs')/h/'angular'/b for h in hosts for b in ['256','512']]
def check(r):
    assert len(r)==45
    a=F(0)
    for i,rec in enumerate(r):
        j,l,h,g,p,m,n,u,k=rec
        assert j==i and l==a and h>l and g-p-m==n>=42749097 and 0<u<=k
        for d in runs:
            t=lines(d/'cross.txt')[1+i+(11 if i>=34 else 0)].split()
            j,ref,x,y,G,P,M,N,U,K=map(int,t)
            assert j==i and ref==int(i>=34) and F(x,7400)==l and F(y,7400)==h
            assert g<=G and p>=P and m>=M and u<=U and k==K
        a=h
    assert a==F(12,37)>F(1580,6341)
rows=[list(map(F,r)) for r in list(csv.reader(open('data/cover.csv')))[1:]]
check(rows)
for i,j,z in [(0,1,1),(29,2,-1),(44,2,-1),(10,3,1),(19,4,-1),(19,5,-1),(19,6,1),(32,7,500),(44,8,-2)]:
    trial=[row[:] for row in rows];trial[i][j]+=F(z,7400) if j in [1,2] else z
    try: check(trial)
    except AssertionError:print('rejected change',i,j,z)
    else: raise ValueError('mutation accepted')
common=0;bad=0;fallback=0
assert all(len(lines(d/'gain.txt'))==4575 for d in runs)
for group in zip(*(lines(d/'gain.txt') for d in runs)):
    bounds=[tuple(map(float,v.split()[:2])) for v in group if not v.startswith('fail')]
    assert all(math.isfinite(x) and math.isfinite(y) and x<=y for x,y in bounds)
    if len(bounds)!=6:fallback+=1
    if bounds:
        common+=1
        if max(x for x,y in bounds)>min(y for x,y in bounds):bad+=1
assert bad==0 and common+fallback==4575
print('nonempty common D intersections',common,'fallback',fallback,'disjoint',bad)
for d in runs:
    b=d.name
    assert lines(d.parent.parent/b/'sector.log')[-1]=='PASS'
    assert float(lines(d.parent.parent/b/'identity.log')[-1].split()[-1])<1e-70
    T=[list(map(F,z.split())) for s in ('ang0','angx0') for z in lines(d/(s+'.txt'))]
    print(d,'min g',float(min(z[4] for z in T)),'max q width',float(max(z[3]-z[2] for z in T)))
    assert min(z[4] for z in T)>F('1.0009') and max(z[3]-z[2] for z in T)<F('.0023')
    assert all(x[1]==y[0] for x,y in zip(T,T[1:]))
    for z in lines(d/'scatter.txt')[1:16]:
        assert -float(z.split()[9])<=float(z.split()[11])
print('PASS')
