"""Independently parse all root trees. No numerical inequalities are inferred here."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from collections import Counter
import hashlib,sys
charts=[((0,2),(0,1),(0,1)),((2,4),(0,1),(0,1)),((4,8),(0,1),(0,1)),
        ((0,F(1,8)),(0,8),(0,1)),((0,F(1,8)),(0,1),(0,4)),((0,F(1,4)),(0,1),(0,1))]
def audit(f):
    b=f.read_bytes();print(f,hashlib.sha256(b).hexdigest())
    rows=b.decode().splitlines()
    if len(rows) != 1152:
        raise ValueError('expected 1152 roots')
    counts={s:Counter() for s in (1,-1,0)}
    for row,(s,c,i) in zip(rows,product((1,-1,0),range(6),range(64))):
        *ids,tree=row.split()
        if list(map(int,ids)) != [s,c,i]:
            raise ValueError('root IDs out of order')
        stream=iter(tree);count=counts[s]
        dims=[F(u-l) for l,u in charts[c]]
        scale=[F(3,8),1,1] if c<3 else [1/x for x in dims]
        def parse(a,w):
            k=next(stream,None)
            if k is None or k not in 'NAX':
                raise ValueError('unknown or failed node')
            count[k]+=1
            if (k=='X') != (c==5 and a[0]*a[2]>F(1,8)):
                raise ValueError('illegal exclusion decision')
            if k!='N':return
            d=max(range(3),key=lambda j:w[j]*scale[j])
            w=w.copy();w[d]/=2
            parse(a,w)
            a=a.copy();a[d]+=w[d]
            parse(a,w)
        widths=[x/4 for x in dims]
        parse([charts[c][d][0]+widths[d]*((i//4**(2-d))%4) for d in range(3)],widths)
        if next(stream,None) is not None:
            raise ValueError('trailing tree data')
    for s,c in counts.items():
        expected={1:(51353,25856,25),-1:(49260,24808,28),0:(42080,21225,14)}
        if (c['A']+c['N'],c['A'],c['X'])!=expected[s]:
            raise ValueError(("unexpected revision or totals",s,c))
        if c['A']+c['X'] != c['N']+384:
            raise ValueError('inconsistent leaf count')
        print("sign",s,"tested",c["A"]+c["N"],"accepted",c["A"],"excluded",c["X"])
    if hashlib.sha256(b).hexdigest()!='b843aeb6820e134cb7314068ead02def444ae5ffdba8f049c4a93bdb7d085a5a':
        raise ValueError("complete forest differs from revision 1")
    return b
root=Path(sys.argv[1])
files=sorted(root.glob('*/*.tree'))
if set(files)!={root/host/(bits+'.tree') for host in ('arm','linux-a','linux-b') for bits in ('256','512')}:
    raise ValueError("wrong host and precision set")
if len({audit(f) for f in files}) != 1:
    raise ValueError('forest mismatch')
print("PASS: six identical complete forests, all exclusion tests exact")
