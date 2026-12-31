"""Run remotely in the collected evidence directory."""
from pathlib import Path
from decimal import Decimal
import re

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

hosts=('arm','x86b','x86c')
def read(kind,h):
    entries={}
    for line in Path(kind+'-'+h+'.txt').read_text().splitlines():
        if ' C=' not in line: continue
        key,val=line.split(' C=')
        k=tuple(key.split())
        require(len(k)==9 and k not in entries)
        entries[k]=val.split(' acc=')[0]
    return entries
cone=[Path('cone-'+h+'.txt').read_text().splitlines()[1:] for h in hosts]
require(cone[0]==cone[1]==cone[2])
require(sum(x.startswith('decimal bracket') for x in cone[0])==8)
print('Three hosts. Cone brackets and coefficients agree to all printed digits.')
def ball(t):
    m=re.fullmatch(r'\[(\S+) \+/- (\S+)\]',t)
    require(m is not None, t)
    a,b=map(Decimal,m.groups())
    require(a.is_finite() and b.is_finite() and abs(a)>b>0, t)
    return a,b

unresolved=0
for dataset,expected in [('grid',52),('repeat',10),('revival',12)]:
    rows=[read(dataset,h) for h in hosts]
    require(all(len(r)==expected for r in rows) and rows[0]==rows[1]==rows[2])
    print(dataset,expected,'identical displayed outcomes per host, excluding runtime and accuracy fields')
    keys=rows[0].keys()
    require({k[0] for k in keys}=={'256','512'})
    require({k[1:] for k in keys if k[0]=='256'}=={k[1:] for k in keys if k[0]=='512'})
    for key,v in sorted(rows[0].items()):
        if key[0]!='256':continue
        hi=rows[0][('512',*key[1:])]
        q,s=ball(hi)
        if v=='nan':
            unresolved+=1
            require(dataset=='grid' and q>0)
            require(key[1:4]==('eq','.98','.1989') and hi!='nan')
            print('UNRESOLVED 256',*key[1:],'512',hi)
            continue
        p,r=ball(v)
        require(abs(p-q)<=r+s)
        print('+' if p>0 else '-',*key[1:],v,'overlaps 512')
require(unresolved==1)
a=Path('base.log').read_text()+Path('scalar-lean.log').read_text()
require('4.37.1' in a and a.count('depends on axioms: [propext, Classical.choice, Quot.sound]')==76)
require('error:' not in a and 'sorryAx' not in a)
require(Path('mut.txt').read_text().count('error: unsolved goals')==34)
print('Lean 4.37.1: 76 standard-axiom reports, 34 unsolved mutation goals')
