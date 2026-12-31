"""Reconstruct the five spin enclosures and calibration directly from integer endpoints."""
import re
from pathlib import Path
from fractions import Fraction as Q
D=Path(__file__).resolve().parent.parent/'polar'
spins=['0.86196985951','0.8619698595246','0.8619698595247867','0.86196985952495','0.86196985954','0.90']
def extract():
    grids=[{} for _ in spins]
    def ingest(file,grids):
        for row in (D/file).read_text().splitlines():
            if not row.startswith('0.'):continue
            s,l,j,n,h,x,*_=row.split()
            low,high=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-32',x).groups())
            key=int(l),int(j)
            g=grids[spins.index(s)]
            assert key not in g and low<=high
            g[key]=low,high
    for name in ['reference','spin','refine']:ingest('inputs/'+name+'.tsv',grids)
    extra=[]
    for group in (['arm'],['x86a','x86b']):
        data=[{} for _ in spins]
        for host in group:
            for part in ('','start/','flanks/'):
                ingest('evidence/'+part+host+'.log',data)
        assert [len(g) for g in data]==[0,182,977,182,0,0]
        extra.append(data)
    for g,l,r in zip(grids,*extra):
        assert l.keys()==r.keys() and g.keys().isdisjoint(l)
        for k,(lo,hi) in l.items():
            a,b=r[k]
            assert max(lo,a)<=min(hi,b)
            g[k]=min(lo,a),max(hi,b)
    nodes=[]; panels=[]
    for i,(s,g) in enumerate(zip(spins,grids)):
        first=[16,16,16,27,34,38,41,44,44,47,47,49,49,51,51,51,51]
        outer=i in (0,4)
        if outer or i==5:first=first[:15]
        stop=91 if len(first)==15 else 97
        assert set(g)=={(l,j) for l,a in enumerate(first) for j in range(a+4*outer,stop)}
        # Absolute omission allowances from the analytical estimates.
        err=168*10**15 if outer else 4*10**15 if i==5 else 192*10**11
        lo=sum(x for x,y in g.values())-err
        hi=sum(y for x,y in g.values())+err
        nodes.append(f'{s} {lo} {hi} {len(g)}\n')
        if i==2:
            for l in range(17):
                sub=[v for (k,_),v in g.items() if k==l]
                panels.append(f'{l} {sum(v[0] for v in sub)} {sum(v[1] for v in sub)}\n')
    return ''.join(nodes),''.join(panels)
