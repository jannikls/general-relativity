"""Verify joint interval intersections with rational endpoints from all replicas."""
from fractions import Fraction as Q
from pathlib import Path
import re
if not __debug__:raise SystemExit('Enable assertions')
base=Path(__file__).resolve().parent/'evidence'
def endpoints(v):
    if v.startswith('['):x,e=map(Q,v[1:-1].split(' +/- '))
    else:x,e=Q(v),Q(0)
    return x-e,x+e
def rows(suite,b):
    if suite=='baseline':
        text='\n'.join(x for x in b.splitlines()[1:] if not x.startswith(('overlap','v=','peak_kib')))
        assert b.count('factor_mutants=REJECTED')==4
        fields=re.findall(r'(\w+)=(\[[^\]]+\]|[\d.e+\-]+)',text)
    elif suite=='cap':
        fields=re.findall(r'^(.+?) = (\[[^\]]+\])$',b,re.M)
        assert b.count('cost polynomial certified on [0,4] using 29 leaves')==1
    else:
        fields=re.findall(r'^(\S+) (\[[^\]]+\])$',b,re.M)
        if suite=='coupled':assert 'dual_boxes 85393 depth 24' in b
    return [(k,endpoints(v)) for k,v in fields]
def common(vs):
    return max(a for a,b in vs)<=min(b for a,b in vs)
cases=['baseline','cap','poisson','coupled']
data={s:[] for s in cases}
for p in ['replica-1.log','replica-2.log','replica-3.log','rebuild.log']:
    src=(base/p).read_text()
    blocks=re.findall(r'^(?:Arb FLINT |FLINT |bits ).*?^(?:PASS|END)$',src,re.S|re.M)
    assert len(blocks)==8
    for i,b in enumerate(blocks):
        suite=cases[i//2]
        assert str(256 if i%2==0 else 512) in b.splitlines()[0]
        data[suite].append(rows(suite,b))
for s,group in data.items():
    keys=[k for k,_ in group[0]]
    assert len(keys)==dict(baseline=200,cap=22,poisson=30,coupled=84)[s],(s,len(keys))
    assert all([k for k,_ in g]==keys for g in group)
    for i,k in enumerate(keys):
        values=[g[i][1] for g in group]
        for offset in range(2):assert common(values[offset::2]),(s,k,offset)
        if s!='baseline' or not k.endswith('_tail'):assert common(values),(s,k)
    print(s,len(keys),'fields, three replicas plus rebuild, both precisions OK')
assert len(re.findall('^(?:cap FAIL|poisson REJECT|coupled REJECT)',src,re.M))==13
print('13 altered numerical inputs rejected')
print('Baseline tail cutoffs vary with precision. Those fields are compared only at equal precision.')
