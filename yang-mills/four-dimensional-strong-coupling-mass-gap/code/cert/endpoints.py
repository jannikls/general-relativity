"""Reproduce the two bounds from machine receipts, plus independent controls."""
from pathlib import Path
import sys,json,hashlib,math
from fractions import Fraction as Q
from controls import readball,powers,dim,logtest
from triality import kernel
from verify3 import run3
from joint import run2
def chars():
    a=Path('logs/wilson256.log').read_text().splitlines()
    b=Path('logs/wilson512.log').read_text().splitlines()
    assert a[:-1]==b[:-1] and [a[-1],b[-1]]==['Wilson characters OK bits='+s for s in ('256','512')]
    out={}
    for n,r in [(2,Q(8232,10000)),(3,Q(115,100))]:
        M,err=powers(n,r,64)
        assert err<Q(1,10**70)
        z=M[0,0];seen=set()
        for row in a:
            if row.startswith('rep %d '%n):
                _,_,p,q,d,c,t=row.split();p,q,d=map(int,(p,q,d))
                assert (p,q) not in seen and d==dim(n,p,q)
                seen.add((p,q))
                for field,v in [(c,M[p,q]/z),(t,M[p,q]/z/d)]:
                    l,h=readball(field)
                    assert l<=v<=h and h-l<=Q(2,10**50)
        assert seen==set(M)
        row,=[row for row in a if row.startswith('2D %d '%n)]
        l,h=readball(row.split()[-1])
        arg=Q(int(M[1,0]*10**60/(n*z)),10**60)
        sig=logtest(arg)
        assert l+Q(1,10**57)<sig<h-Q(1,10**57) and h-l==Q(1,10**45)
        out[n]=row.split()[-1]
    bins=[row.split() for row in a if row.startswith('bin ')]
    assert len(bins)==128
    for j,(_,i,x,u,y,m) in enumerate(bins,1):
        assert j==int(i) and readball(u)[1]<Q(200225,10**6) and readball(m)[1]<Q(81,1000)
        for group,field,val,r in [(2,x,u,8232),(3,y,m,11500)]:
            v=Q(r*j,1280000);l,h=readball(field);assert l<=v<=h
            M,err=powers(group,v,24,1)
            lo,hi=readball(val)
            f=v/3 if group==3 else Q(1,2)
            assert lo<=f*M[1,0]/(M[0,0]+err) and f*(M[1,0]+err)/M[0,0]<=hi
    w=kernel(1150);seen=set()
    for row in a:
        if row.startswith('ring '):
            _,i,j,h,*vals=row.split();k=tuple(map(int,[i,j,h]))
            assert k not in seen and len(vals)==6;seen.add(k)
            for x,y in zip(w[k],vals):
                l,r=readball(y)
                assert l-Q(1,10**23)<=x<=r+Q(1,10**23) and r-l<=Q(2,10**18),(k,float(x),y)
    assert seen==set(w)
    print('Wilson normalization, planar digits, 128 intervals and 504 tensor bounds checked',flush=True)
    return out
if __name__=='__main__':
    assert __debug__

    result=dict(planar=chars(),SU2=run2(),SU3=run3())
    raw=json.dumps(result,indent=2)+'\n'
    p=Path('logs/bounds.json')
    if '--record' in sys.argv:p.write_text(raw)
    assert raw==p.read_text()
    print('Endpoint arithmetic PASS')
