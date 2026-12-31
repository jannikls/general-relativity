"""Independent scalar replay. No imports from builder, FLINT or symbol packages."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from itertools import product, permutations
from math import factorial
from pathlib import Path
import json,csv,sys
D=Path('data')

def bareiss(a):
    a=[r[:] for r in a]
    n=len(a)
    sign=last=1
    for j in range(n-1):
        if not a[j][j]:
            k=next(i for i in range(j+1,n) if a[i][j])
            a[j],a[k]=a[k],a[j]
            sign=-sign
        for i,k in product(range(j+1,n),repeat=2):
            q,r=divmod(a[i][k]*a[j][j]-a[i][j]*a[j][k],last)
            assert not r
            a[i][k]=q
        last=a[j][j]
    return sign*a[-1][-1]

def bracket(x,y):return x[0]*y[1]-x[1]*y[0]
def scalar(soft,h,k,G):
    a,b=zip(*soft)
    l=((1,0),(-k,1))+a
    t2=tuple(-sum(x[1]*y[j] for x,y in soft) for j in range(2))
    t1=tuple(-sum((x[0]+k*x[1])*y[j] for x,y in soft) for j in range(2))
    t=(t1,t2)+b
    assert bracket(t1,t2)
    assert all(sum(x[i]*y[j] for x,y in zip(l,t))==0 for i,j in product(range(2),repeat=2))
    T=[[[bracket(x,y) for y in u] for x in u] for u in (l,t)]
    pos=[i for i,z in enumerate(h) if z]
    neg=[i for i,z in enumerate(h) if not z]
    out=[0]*len(G)
    for p,q in product(permutations(pos),permutations(neg)):
        r=p+q
        for j,g in enumerate(G):
            v=1
            for typ,edges in enumerate(g):
                for i,u in edges:
                    v*=T[typ][r[i]][r[u]]
                    if not v:break
                if not v:break
            out[j]+=v
    return out

def coeff(values,e):
    poly=[1]
    ans=[0]*len(values[0])
    for j in range(len(values)):
        for i,x in enumerate(values[0]):
            q,r=divmod(x,factorial(j))
            assert not r
            if j>=e:ans[i]+=q*poly[e]
        poly=[u-j*v for u,v in zip([0]+poly,poly+[0])]
        values=[[y-x for x,y in zip(a,b)] for a,b in zip(values,values[1:])]
    return ans

def check(bundle):
    sectors={}
    for t in csv.DictReader(open(D/'counts.tsv'),delimiter='\t'):
        w,m,d,a,b,z0,z1,z2,z3,z4,n=map(int,t.values())
        assert a+b==m and 2*m+d==w and n==z0-z1+z2-z3+z4>=0
        assert (w,m,b) not in sectors
        sectors[w,m,b]=n
    assert set(sectors)=={(w,m,b) for w in range(6,17,2) for m in range(3,w//2+1) for b in range(m+1)}
    assert all(sectors[w,m,m-b]==n for (w,m,b),n in sectors.items())
    todo={k for k,n in sectors.items() if n and k[1]>=4 and k[2]*2<=k[1]}
    results={}
    nr=0
    for z in bundle:
        w,m,b,n,G=[z[t] for t in ('w','m','b','n','graphs')]
        key=w,m,b
        todo.remove(key)
        assert len(G)==n==sectors[key]
        for g in G:
            assert len(g)==2 and sum(map(len,g))==w
            assert all(0<=i<j<m for s in g for i,j in s)
            for i in range(m):
                x,y=[sum(i in edge for edge in s) for s in g]
                assert x-y==(4 if i<m-b else -4)
        for label in ('fourth','augmented'):
            M=z[label]
            assert len(M['tags'])==len(M['rows'])==n
            for i,((soft,h,c,d),row) in enumerate(zip(M['tags'],M['rows'])):
                assert len(soft)==m-2 and len(h)==m and set(h)<={0,1} and sum(h)==m-b
                assert all(len(pt)==2 and all(len(x)==2 and any(x) for x in pt) for pt in soft)
                if label=='fourth':assert d==4 and c==0
                else:
                    assert 1<=c<=m-2 and all(bracket(x,y)==0 for pt in soft[:c] for x,y in zip(pt,soft[0]))
                    if i<M['old']:assert d>=m-c
                    else:assert m-c==5 and d==4
                e=d-4*(h[0]-h[1])
                assert 0<=e<=w and d>=4
                assert coeff([scalar(soft,h,k,G) for k in range(w+1)],e)==row
                nr+=1
            assert bareiss(M['rows'])==int(M['det'])!=0
        A=z['augmented']
        r=A['old']
        assert r==n or (w==16 and (m,b) in [(7,0),(8,0),(8,2),(8,3)] and r==n-1)
        if r<n:
            x,=A['null']
            assert len(x)==n and any(x)
            dots=[sum(i*j for i,j in zip(x,row)) for row in A['rows']]
            assert dots[:-1]==[0]*r and dots[-1]
            print('old null',key,x,'augmented image',dots)
        results[key]=results[w,m,m-b]=r
        print('exact',key,n,'det4',z['fourth']['det'],'detAug',A['det'],flush=True)
    assert not todo
    lower=0
    for w in range(8,17,2):
        N=sum(n for (v,m,b),n in sectors.items() if v==w)
        R=sum(r for (v,m,b),r in results.items() if v==w)
        print('weight',w,'plane',R,'fourth and augmented',N,'/',N)
        if w<16:lower+=N
    assert (lower,N,R)==(72,148,140)
    print('PASS',nr,'scalar-interpolated rows',len(bundle)*2,'Bareiss determinants')
if __name__=='__main__':
    check(json.load(open(sys.argv[1] if len(sys.argv)>1 else D/'screens.json')))
