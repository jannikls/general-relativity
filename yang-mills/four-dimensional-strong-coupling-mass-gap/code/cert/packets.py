"""Bounds for the strand expansion. All scalar comparisons use rational arithmetic."""
from geometry import *
from itertools import permutations
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
def links(x,i):
    for j in range(4):
        if j!=i:
            for y in (x,mov(x,j,-1)):
                yield sorted(square(y,i,j),key=lambda p:color(*p))
def orbit():
    roots=[((0,0,0,0),dirs[3])]
    roots=[(v,w) for v in roots for w in nb(v)[::2]]
    def enc(v):
        x,i=v
        return 4*sum((a+32)*64**j for j,a in enumerate(x))+i
    def key(a,b):
        x,i=a
        return parity(x),i,enc(b)-enc(a)
    A={}
    sites=set()
    labels_orbit=set()
    first=next((x,i) for x in product(range(2),repeat=4) for i in range(4) if color(x,i)==3)
    for p in permutations(range(4)):
        for y in product(range(2),repeat=4):
            def move(v,s):
                x,i=v
                return mov(tuple(y[j]+s[j]*x[p.index(j)] for j in range(4)),p[i],-(s[p[i]]<0)),p[i]
            ok={i:set() for i in range(4)}
            for x in product(range(2),repeat=4):
                for i in range(4):ok[color(x,i)].add(color(*move((x,i),(1,)*4)))
            if ok[0]!={0} or ok[3]!={3} or len(ok[1])!=1:continue
            for s in product([-1,1],repeat=4):
                l=move(first,s)
                labels_orbit.add((parity(l[0]),l[1]))
                for j,(a,b) in enumerate(roots):
                    a,b=move(a,s),move(b,s)
                    A[key(a,b)]=min(A.get(key(a,b),9),2*j)
                    A[key(b,a)]=min(A.get(key(b,a),9),2*j)
                    sites.add((parity(a[0]),a[1]))
    assert len(A)==192 and len(sites)==32 and len(labels_orbit)==16,(len(A),len(sites))
    profiles={tuple(sorted(A[key(a,b)] for b in nb(a))) for a in reps}
    labels=[(x,i) for x in product(range(2),repeat=4) for i in range(4) if color(x,i)==3]
    assert profiles=={tuple(sorted(A[key(b,c)] for _,b,c,_ in links(*l))) for l in labels}
    assert len(profiles)==1
    return {2*j:(enc(a),enc(b)) for j,(a,b) in enumerate(roots)},profiles.pop()

@lru_cache(None)
def short():
    # Charge exact odd multiplicities at one label, including winding and repeats.
    @lru_cache(None)
    def adjacent(v):
        return [(c if b==v else b,d) for _,b,c,d in links(*v)]
    labels=[(x,i) for x in product(range(2),repeat=4) for i in range(4) if color(x,i)==3]
    counts=[Counter() for _ in range(7)]
    for label in labels[:1]:
        ids={label:1}
        for _,u,v,d in links(*label):
            assert d==label
            dist={u:0}
            for r in range(6):
                for a in list(dist):
                    for w,_ in adjacent(a):dist.setdefault(w,r+1)
            def dfs(a,b,mask,n):
                if b==u and a!=v and mask%2:counts[n//2][mask]+=1
                if n==12:return
                for c,d in adjacent(b):
                    if c!=a and dist.get(c,11)<=11-n:dfs(b,c,mask^ids.setdefault(d,1<<len(ids)),n+1)
            dfs(u,v,1,1)
    assert not (set(counts[2])&set(counts[3]))
    return [max(c.values(),default=0) for c in counts]
@lru_cache(None)
def inputs():
    roots,profile=orbit()
    W={};T={};M={};ratio=None
    for l in Path('logs/strands.log').read_text().splitlines()[:-1]:
        k,*a=l.split();v=list(map(int,a))
        if k=='ratio':ratio,=v;continue
        if k=='memory':M[v[0]]=Q(v[-1],10**12);continue
        z,h,n,x,*y=v;assert z==0
        if k=='root':assert (n,x)==roots[h]
        if k=='balanced':W[h,n]=x
        if k=='torus':T[h,n]=(Q(x,10**15),Q(y[0],10**15))
    assert ratio==994467 and M[24]<=Q(8945,10000)
    assert 'memory 24 700028740982 894495769442' in Path('logs/strands.log').read_text()
    w=[0,0]+[max(W[h,n] for h in profile) for n in range(4,23,2)]
    assert w[:8]==[0,0,0,4,1,60,476,3736]
    assert [sum(W[h,n] for h in profile) for n in range(4,15,2)]==[0,24,4,360,2808,22008]
    assert sorted(tuple(W[h,n] for n in range(16,23,2)) for h in sorted(set(profile)))==[
        (30072,261728,2262664,19931040),(31145,274880,2378528,20901844)]
    return profile,T,w,M
def hexagons():
    hist=Counter()
    for u in reps:
        # Distinct hexagons can use the same pair. Keep the whole word.
        words=set()
        def walk(vs,s):
            if len(vs)==7:
                if vs[-1]==u and not s:words.add(min(tuple(vs),tuple(reversed(vs))))
                return
            for _,b,c,d in links(*vs[-1]):
                w=c if vs[-1]==b else b
                if w not in vs or (w==u and len(vs)==6):walk(vs+[w],s^{d})
        walk([u],set())
        assert len(words)==12
        for pair in combinations(nb(u),2):
            hist[sum(any(x in pair for x in (p[1],p[-2])) for p in words)]+=1
    assert hist=={7:384,8:96}
    return dict(hist)
