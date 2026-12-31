"""Finite spectral prefix option for either the infrared or scaled chart."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from flint import arb
from functools import lru_cache
def lo(x):return x.lower()
def hi(x):return x.upper()
@lru_cache(None)
def table(k):
    t=[]
    for row in open('l%d.txt'%k):
        i,*r=map(int,row.split())
        assert i==len(t) and len(r)%2==1 and all(v>=0 for v in r[1::2])
        t.append(r)
    assert len(t)==600
    return t
def reduce(a,b,x,y,m,edges,vs,cost,div=None):
    if not a>0:return cost[0]
    left=max(0,int(lo(100*x/b).floor().unique_fmpz()))
    right=int(hi(100*y/a).floor().unique_fmpz())+1
    if right>600:return cost[0]
    rows=table(int((2*m).unique_fmpz()))[left:right]
    n=min(map(len,rows));best=cost[0];acc=arb(0)
    for j in range(0,n,2):
        q=lo(arb(min(r[j] for r in rows))/10**8)
        if div is not None:q=lo(q*a/div) if q>0 else arb(0)
        k=0
        while k<len(edges) and edges[k]<q:k+=1
        if k==len(edges):return min(hi(acc),best)
        best=min(best,hi(acc+cost[k]))
        if j+1<n:
            g=arb(max(r[j+1] for r in rows))/10**8
            acc+=b*g*vs[k]/2
    return best
