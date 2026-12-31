"""Run only after products.py has finished. No cached data feed the reduction."""
import csv,math,hashlib
from decimal import Decimal as D
from pathlib import Path
def check(v,*args):
    if not v:raise ValueError(args)
def rows(name):
    with open(name+'.csv') as f:return list(csv.reader(f))[1:]
def compare(a,b,idx,n=1):
    x=rows('out/'+a); y=rows('results/'+b)
    check(len(x)==len(y) and len({tuple(row[:n]) for row in x})==len(x) if n else len(x)==len(y),a,b)
    if n: x.sort(); y.sort()
    maxerr=0
    for u,v in zip(x,y):
        check(u[:n]==v[:n],u,v)
        for k,t in enumerate(idx,n):
            if not u[k] or not v[t]:check(u[k]==v[t]);continue
            f,g=float(u[k]),float(v[t])
            maxerr=max(maxerr,abs(f-g))
            check(math.isclose(f,g,rel_tol=1e-11,abs_tol=1e-12),a,u,v)
    print(a,b,len(x),'rows, max absolute discrepancy in tabular units',maxerr)
compare('quantiles','sirens',range(2,7),2)
compare('legacy','original3',[1,5,6,7])
compare('revised','updated',[2,6,7,8],2)
compare('magnitudes','folded',[2,3],2)
compare('polarization','ssb',[1,2])
compare('counts','inventory',range(2,6),2)
compare('early','bright2017',range(1,6),0)
compare('control','H0_control',range(1,7))
check(sorted(rows('out/selections'))==sorted(rows('results/events')))
check(sorted(row[:3] for row in rows('out/fractions'))==sorted(r[:2]+[r[3]] for r in rows('results/fractions')))
print('event lists and 12 exact fractions match')
log=Path('out/products.log').read_text()
pairs=[(g,p,D(u),D(v)) for g,p,u,v in (s.split() for s in Path('results/draws.txt').read_text().splitlines())]
for key,b in [('PAIR_DIGEST',''.join(f'{g} {p} {u.normalize()} {v.normalize()}\n' for g,p,u,v in sorted(pairs)).encode()),('GRID_DIGEST',Path('results/bright.txt').read_bytes())]:
    h=hashlib.sha256(b).hexdigest()
    check(key+' '+h in log,key,h)
    print('verified',key,h)
