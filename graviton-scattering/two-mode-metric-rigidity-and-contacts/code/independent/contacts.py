"""Cycle index and exact restriction in alternative spin frames.
Read the exhibited basis as input witnesses only. No target code imported."""
from itertools import product, permutations, combinations
from functools import cache
import math,ast,json,random
import sympy as s
from flint import fmpz_mpoly_ctx
from collections import Counter,defaultdict
from pathlib import Path
@cache
def cycles(a):
    ans=Counter()
    for P in permutations(range(a)):
        left=set(P);parts=[]
        while left:
            i=next(iter(left));j=i;size=0
            while j in left:left.remove(j);size+=1;j=P[j]
            parts.append(size)
        ans[tuple(sorted(parts))]+=1
    return ans
@cache
def spins(c):
    a=Counter({0:1})
    for length,degree in c:
        nxt=Counter()
        for v in range(-degree,degree+1,2):
            for x,m in a.items():nxt[x+length*v]+=m
        a=nxt
    return a
@cache
def assign(lengths,t):
    if not lengths:return [()] if not t else []
    l=lengths[0]
    return [(v,)+rest for v in range(t//l+1) for rest in assign(lengths[1:],t-l*v)]
def terms(a,b,N):
    vals=[]
    for e in range(min(4,N)+1):
        tot=0
        for c,mc in cycles(a).items():
            for d,md in cycles(b).items():
                for js in assign(c+d,N-e):
                    X,Y=[spins(tuple(sorted((k,j+4*int((i<len(c))==side)) for i,(k,j) in enumerate(zip(c+d,js))))) for side in (True,False)]
                    for ext in combinations([(1,1),(1,-1),(-1,1),(-1,-1)],e):
                        l=sum(t[0] for t in ext);r=sum(t[1] for t in ext)
                        tot+=mc*md*(X[-l]-X[2-l])*(Y[-r]-Y[2-r])
        q,z=divmod(tot,math.factorial(a)*math.factorial(b));assert not z
        vals.append((-1)**e*q)
    return vals
rng=random.Random(741717)
ctx=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(24)))
def neg(x):return (-x[0],-x[1])
def plus(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(a,x):return (a*x[0],a*x[1])
def wedge(u,v):return u[0]*v[1]-u[1]*v[0]
def close(l,t,i,j):
    assert wedge(l[i],l[j])==1
    for a,b,sg in [(i,j,1),(j,i,-1)]:
        t[a]=(0,0)
        for k in range(len(l)):
            if k not in (i,j):t[a]=plus(t[a],mul(sg*wedge(l[b],l[k]),t[k]))
def apply(edges,pt,grp):
    n=len(pt[0])
    assert all(sum(x[i]*y[j] for x,y in zip(*pt))==0 for i,j in product(range(2),repeat=2))
    wr={(z,i,j):wedge(V[i],V[j]) for z,V in enumerate(pt) for i,j in permutations(range(n),2)}
    row=[]
    for F in edges:
        ans=0
        for P in grp:
            value=1
            for z,E in enumerate(F):
                for i,j in E:
                    value=value*wr[z,P[i],P[j]]
                    if value==0:break
                if value==0:break
            ans+=value
        row.append(ans)
    return row
def charts(a,b,i,j):
    n=a+b
    A=[k for k in range(a) if k not in (i,j)];B=[k for k in range(a,n) if k not in (i,j)]
    for mode in ('L','T','opposite','plane0','planeL','planeT','parallelA','parallelB'):
        g=iter(ctx.gens())
        def z():return (next(g),next(g))
        L=[None]*n;T=[None]*n
        # Both preferred spinors are e1. Hard axes are a unimodular pair.
        e=(1,0)
        for k in A:L[k]=e;T[k]=z()
        for k in B:T[k]=e;L[k]=z()
        if mode.startswith('plane'):
            for k in A:T[k]=(T[k][0],0)
            for k in B:L[k]=(L[k][0],0)
        if mode[-1] in 'LT':
            U,V=(L,T) if mode[-1]=='L' else (T,L)
            U[i]=(1,1);U[j]=(1,2);close(U,V,i,j)
        else:
            c=next(g) if A and B else 0
            for arr,idx,t in [(T,A,c),(L,B,-c)]:
                if idx:
                    arr[idx[-1]]=(t,0)
                    for k in idx[:-1]:arr[idx[-1]]=plus(arr[idx[-1]],neg(arr[k]))
            if mode.startswith('parallel'):
                arr,idx,U=(T,A,L) if mode=='parallelA' else (L,B,T)
                if not idx:continue
                q=z();arr[idx[-1]]=plus(arr[idx[-1]],neg(q))
                scale=next(g);U[i]=U[j]=e
                arr[i]=mul(scale,q);arr[j]=mul(1-scale,q)
            else:
                L[i]=L[j]=z();T[i]=z();T[j]=neg(T[i])
        yield mode,(L,T)
def rows(vals):
    dic=defaultdict(lambda:[0]*len(vals))
    for j,P in enumerate(vals):
        for mon,v in (ctx.constant(0)+P).to_dict().items():dic[mon][j]=int(v)
    return list(dic.values())
def generic(n):
    def x():return (rng.randint(-13,13),rng.randint(-13,13))
    L=[(2,1),(1,1)]+[x() for _ in range(n-2)];T=[x() for _ in range(n)]
    close(L,T,0,1);return L,T
def difference(F,grp,n):
    L,T=generic(n);V=[]
    for k in (0,2,4,6):
        l,t=L.copy(),T.copy()
        t[0]=plus(t[0],mul(-k,t[1]));l[1]=plus(l[1],mul(k,l[0]))
        V.append(apply(F,(l,t),grp))
    return [a-3*b+3*c-d for a,b,c,d in zip(*V)]
def same_space(A,B):
    M,N=s.Matrix(A),s.Matrix(B)
    assert M.rank()==N.rank()==s.Matrix(A+B).rank()
    return M.rank()
data=json.load(open('logs/contact.json'));records={}
for w in (8,10,12,14):
    totals=[0]*4
    for n in range(4,w//2+1):
        for b in range(n//2+1):
            a=n-b;N=w-2*n;k=(w,a,b,N);e=terms(a,b,N)
            dim=sum(e);assert dim>=0
            assert (' '.join(map(str,k))+' Euler terms '+str(e)+' dim '+str(dim)+'\n') in Path('logs/count.txt').read_text()
            if not dim:assert str(k) not in data;continue
            rec=data[str(k)]
            assert rec['euler']==e
            F=rec['edges'];assert len(F)==dim
            for E in F:
                assert sum(len(t) for t in E)==w
                deg=[[sum(list(edge).count(i) for edge in side) for i in range(n)] for side in E]
                assert [l-r for l,r in zip(*deg)]==[4]*a+[-4]*b
            grp=[x+y for x,y in product(permutations(range(a)),permutations(range(a,n)))]
            G=[apply(F,pt,grp) for pt in rec['points']]
            assert G==rec['genericRows'] and int(rec['minor'])==s.Matrix(G).det(method='berkowitz')!=0
            fresh=[apply(F,generic(n),grp) for _ in range(dim+1)]
            assert s.Matrix(fresh).rank()==dim
            pp=[];plane=[]
            for i,j in [(0,1)]+([(0,a)] if b else [])+([(a,a+1)] if b>=2 else []):
                for mode,pt in charts(a,b,i,j):
                    block=rows(apply(F,pt,grp))
                    pp.extend(block)
                    if mode.startswith('plane'):plane.extend(block)
            vp=same_space(pp,rec['ppRows']);vl=same_space(plane,rec['planeRows'])
            hh=dim if b else same_space([difference(F,grp,n) for _ in range(dim+2)],rec['hardRows'])
            assert [dim,vp,vl,hh]==rec['ranks'] and hh==dim
            print(k,'Euler',e,'independent ranks',dim,vp,vl,hh)
            for j,(label,rank) in enumerate(zip(('generic','pp','plane','hard'),(dim,vp,vl,hh))):
                totals[j]+=(1+int(a!=b))*rank
                if rank and not (b and label=='hard'):
                    M=s.Matrix(rec[label+'Rows'])
                    records[f'{label}_{w}_{a}_{b}']=M.extract(M.T.rref()[1],M.rref()[1])
    print('total',w,totals)
tokens=iter(Path('logs/contact-minors.txt').read_text().split())
assert int(next(tokens))==len(records)==50
for _ in range(50):
    name=next(tokens);n=int(next(tokens));d=int(next(tokens))
    A=s.Matrix(n,n,[int(next(tokens)) for _ in range(n*n)])
    assert records.pop(name)==A and A.det(method='berkowitz')==d!=0
assert not records and next(tokens,None)==None
print('50 named minors bound to rows and determinants. PASS')
