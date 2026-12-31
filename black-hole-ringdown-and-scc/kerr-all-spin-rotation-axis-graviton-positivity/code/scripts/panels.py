"""Check intersections, failure sets, selection and rounding at every precision."""
import csv,math
from pathlib import Path
from fractions import Fraction as Q
def require(test):
    if not test: raise ArithmeticError('certificate mismatch')
def read(d,f):return (d/(f+'.txt')).read_text().splitlines()
rows=list(csv.reader(open('data/cover.csv')))[1:]
paths=[Path('logs')/h/'angular'/b for h in 'ABC' for b in ('256','512')]
lower=[]; lengths=[]; failed=0
for group in zip(*(read(p,'gain') for p in paths),strict=True):
    if any(v.startswith('fail') for v in group):
        require(all(v.startswith('fail') for v in group))
        failed+=1
        lower.append(None)
    else:
        iv=[tuple(map(float,v.split()[:2])) for v in group]
        require(all(math.isfinite(x) and math.isfinite(y) and x<=y for x,y in iv))
        require(max(x for x,y in iv)<=min(y for x,y in iv))
        require(len(set(x>0 for x,y in iv))==1)
        lower.append(iv[0][0])
require(len(lower)==4575 and failed==31)
print('six runs, common intervals',len(lower)-failed,'failures',failed)
idx=read(paths[0],'index')
for p in paths:
    require(read(p,'index')==idx)
    for b in ['cross','ledger']:
        data=read(p,b)
        if b=='cross':data=data[1:-1]
        require(len(data)==56)
        for n,line in enumerate(data):
            i,ref,l,h,g,p1,p2,net,u,k=map(Q,line.split())
            require(i==(n if n<45 else n-11) and ref==int(n>=45))
            require(g-p1-p2==net and 0<u<=k)
            if ref==int(i>=34):
                scale=7400 if b=='cross' else 1
                require([i,l/scale,h/scale,g,p1,p2,net,u,k]==list(map(Q,rows[int(i)])))
selected=[];total=0
for i,row in enumerate(rows):
    v=[n for n,s in enumerate(idx) if s.startswith(f'{i} {int(i>=34)} ')]
    used=sum(lower[n]!=None and lower[n]>0 for n in v)
    require((used,len(v))==tuple(map(int,row[-2:])))
    selected+=v;total+=used
print('selected',len(selected),'used',total,'failed',sum(lower[n]==None for n in selected))
require(len(selected)==3827 and total==3569)
print('PASS all component comparisons')
