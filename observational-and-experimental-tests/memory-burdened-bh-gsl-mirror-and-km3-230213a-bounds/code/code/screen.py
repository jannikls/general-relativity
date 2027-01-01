"""Reconstruct every node independently of the C++ program, using decimal arithmetic."""
if not __debug__: raise SystemExit("run without -O")
from decimal import Decimal as D, getcontext
from pathlib import Path
import csv
getcontext().prec=60
def read(name):
    for line in Path('data/'+name+'.txt').read_text().splitlines():
        yield [D(x) if x!='nan' else D(0) for x in line.split()]
mass={r[0]:max(r[1:8]) for r in read('thoss') if 1000<=r[0]<10**10}
yields={r[0]:r[1:] for r in read('dmfold')}
assert len(mass)==131 and list(mass)==list(yields)
edges={r[0]:r[1:] for r in read('chianese')}
assert len(edges)==21
pi=D('3.14159265358979323846264338327950288419716939937510582097494')
with open('results/window.csv') as f:
    summary=list(csv.DictReader(f))
assert len(summary)==7
print('k after_seven retained first_g last_g max_photon max_other max_KM')
for j,t in enumerate(summary):
    k=D(j)/2
    assert k==D(t['k'])
    edge=D(0)
    if k>=1:
        if k in edges: edge=max(edges[k])
        else: edge=max((a*b).sqrt() for a,b in zip(edges[k-D('.1')],edges[k+D('.1')]))
    first=[m for m in mass if mass[m]<=k]
    grid=[m for m in first if m>edge]
    assert len(grid)==int(t['baseline_nodes'])
    if grid:
        assert grid==[m for m in mass if grid[0]<=m<=grid[-1]]
        for m,key in [(grid[0],'Mq_first_g'),(grid[-1],'Mq_last_g')]:
            assert abs(2*D(t[key])/m-1)<D('5e-9')
        values=[]
        for m in grid:
            K,I,A,W,*p=yields[m]
            assert len(p)==28
            den=(pi.sqrt()*m/D('2.176434e-5'))**j
            values.append((max(p)/den,(I+A)/den,K/den))
        maxg,maxo,maxk=map(max,zip(*values))
        assert maxg<1 and maxo<D(10).ln() and maxk<3
        print(k,len(first),len(grid),*[format(v,'.9g') if v else '0' for v in [grid[0]/2,grid[-1]/2,maxg,maxo,maxk]])
    else: print(k,len(first),0)
