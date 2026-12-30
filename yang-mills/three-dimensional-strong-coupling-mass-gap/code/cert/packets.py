"""Parity repair in degree four, exact rational recheck of all tails."""
from geometry import *
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
def arc(v,w):return 3*parity(v[0])+v[1],nb(v).index(w)
@lru_cache(None)
def short():
    @lru_cache(None)
    def adjacent(v):
        return [(c if b==v else b,d) for _,b,c,d in links(*v)]
    out=[]
    for label in labels:
        counts=[Counter() for _ in range(9)]
        ids={label:1}
        for _,u,v,d in links(*label):
            assert d==label
            dist={u:0}
            for r in range(8):
                for a in list(dist):
                    for w,_ in adjacent(a):dist.setdefault(w,r+1)
            def dfs(a,b,mask,n):
                if b==u and a!=v and mask%2:counts[n//2][mask]+=1
                if n==16:return
                for c,d in adjacent(b):
                    if c!=a and dist.get(c,17)<=15-n:dfs(b,c,mask^ids.setdefault(d,1<<len(ids)),n+1)
            dfs(u,v,1,1)
        out.append([tuple(c[m] for c in counts) for m in set().union(*counts)])
    return out
@lru_cache(None)
def inputs():
    W={};T={}
    for l in Path('logs/returns256.log').read_text().splitlines()[:-1]:
        k,*a=l.split()
        if k not in ("balanced","torus"):continue
        z,h,n,x,*y=map(int,a)
        if k=='balanced':W[z,h,n]=x
        if k=='torus':T[z,h,n]=(Q(x,10**15),Q(y[0],10**15))
    profiles=[[arc(v,w) for w in nb(v)] for v in reps]
    profiles+=[[arc(b,c) for _,b,c,_ in links(*l)] for l in labels]
    all_arcs=set(sum(profiles,[]))
    assert len(all_arcs)==48 and len(W)==576 and len(T)==1920
    w=[0,0]+[max(W[z,h,n] for z,h in all_arcs) for n in range(4,27,2)]
    return profiles,W,T,w
@lru_cache(None)
def memory():
    lines=Path('logs/returns256.log').read_text().splitlines()
    assert lines[0]=='memory 12 327904'
    b=[Q(1)]
    for l in lines[1:]:
        if l.startswith('bound'):
            _,n,v=l.split();assert int(n)==len(b)
            b.append(Q(int(v),10**12))
        if l.startswith('perron'):
            _,c,lo,hi=l.split();c=Q(int(c),10**8);A=Q(int(hi),int(lo))
    assert len(b)==51 and all(x>0 for x in b)
    return b,c,A

