if not __debug__: raise SystemExit(90)
"""Independent exact tests. Enumerate epsilon pairings as multigraphs, without tensor matching."""
from itertools import permutations, product, combinations
from functools import lru_cache
from math import prod
from sympy import symbols, expand, Matrix, Rational as R, Poly
from random import Random

def compositions(n, k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for v in compositions(n-i,k-1):
                yield (i,)+v

@lru_cache(None)
def graphs(d):
    if not any(d): return [()]
    if 2*max(d)>sum(d): return []
    i=next(i for i,e in enumerate(d) if e)
    ans=[]
    for q in compositions(d[i],len(d)-i-1):
        if any(a>b for a,b in zip(q,d[i+1:])): continue
        new=(0,)*(i+1)+tuple(b-a for a,b in zip(q,d[i+1:]))
        first=tuple((i,j,e) for j,e in enumerate(q,i+1) if e)
        ans.extend(first+z for z in graphs(new))
    return ans

def orbits(H,r):
    n=len(H)
    group=[p for p in permutations(range(n)) if tuple(H[i] for i in p)==tuple(H)]
    def move(M,p):
        s=1; xs=[]
        for a,b,e in M:
            i,j=p[a],p[b]
            if j<i: i,j=j,i; s*=(-1)**e
            xs.append((i,j,e))
        return tuple(sorted(xs)),s
    seen=set()
    for d in compositions(2*r,n):
        A,B=(graphs(tuple(e+4*(h==x) for h,e in zip(H,d))) for x in '-+')
        for u,v in product(A,B):
            if (u,v) in seen: continue
            terms={}
            for p in group:
                a,s=move(u,p); b,t=move(v,p)
                seen.add((a,b)); terms[a,b]=terms.get((a,b),0)+s*t
            T=[(a,b,c) for (a,b),c in terms.items() if c]
            if T: yield T

def det(x,y): return x[0]*y[1]-x[1]*y[0]
def brackets(L): return {(i,j):expand(det(L[i],L[j])) for i,j in combinations(range(len(L)),2)}
def row(T,K):
    A,B=K
    return sum(c*prod(A[i,j]**k for i,j,k in a)*prod(B[i,j]**k for i,j,k in b) for a,b,c in T)
def rank(rows):
    # integer fraction-free elimination, very few columns
    D={}
    for v in rows:
        v=list(v)
        for i in range(len(v)):
            a=v[i]
            if a==0: continue
            if i not in D: D[i]=v; break
            w=D[i]; v=[w[i]*x-a*y for x,y in zip(v,w)]
    return len(D)
gen=Random(311223)
def point(): return tuple(gen.randint(-7,7) for _ in range(2))
def close(A,B,soft):
    d=det(A,B)
    L=[A,B]+[x for x,y in soft]
    U=[tuple(-sum(det(x,B)*y[i] for x,y in soft)/d for i in (0,1)),
       tuple(-sum(det(A,x)*y[i] for x,y in soft)/d for i in (0,1))]+[y for x,y in soft]
    assert all(expand(sum(a[i]*b[j] for a,b in zip(L,U)))==0 for i,j in product(range(2),repeat=2))
    return brackets(L), brackets(U)
def softs(H,pp):
    z=(1,0)
    return [((z,((1 if "+" not in H else 0),k+2)) if h=='-' else ((0,k+2),z)) if pp else (point(),point()) for k,h in enumerate(H[2:])]
def samples(H,pp,n=8):
    ls=[]
    while len(ls)<n:
        A=tuple(map(R,point())); B=point()
        if not det(A,B): continue
        K=close(A,B,softs(H,pp))
        if all(K[0][i,j]*K[1][i,j]!=0 for i,j in ((0,2),(0,3))) or len(H)==5 and pp:
            ls.append(K)
    return ls

# 1. Three legs on both irreducible branches
L=[(1,2),(3,1),(-4,-3)]; T=[(2,5)]*3
for r in range(4):
    survivors={}
    for i in range(4):
        H='-'*i+'+'*(3-i)
        for b,K in enumerate(((brackets(L),brackets(T)),(brackets(T),brackets(L)))):
            q=sum(row(o,K)!=0 for o in orbits(H,r))
            if q: survivors[H,b]=q
    print('cubic',r,survivors)
    assert survivors==({('---',0):1,('+++',1):1} if r==0 else {})

def channels(K):
    a,b=K
    s,t,u=[a[0,i]*b[0,i] for i in (1,2,3)]
    assert expand(s+t+u)==0
    return s,t,u
def basis(H,r,K):
    A,B=K; s,t,u=channels(K)
    if H=='-+-+':
        return [A[0,2]**4*B[1,3]**4*t**(r-2*j)*(s*u)**j for j in range(r//2+1)]
    if H=='----':
        pre=(A[0,2]*A[1,3]/t)**4; weight=4+r
    else:
        pre=(B[2,3]/A[0,1]*A[0,1]*A[0,2]*A[1,2])**4; weight=r-2
    return [pre*(s*s+t*t+u*u)**i*(s*t*u)**j for i in range(8) for j in range(8) if 2*i+3*j==weight]
# 2..10. Equal-helicity Bose symmetrization, exact rank across both loci, joint span.
for H,rs,expected in [('-+-+',range(3),[(1,1),(1,1),(2,2)]),('----',range(4),[(1,1),(1,0),(2,1),(1,0)]),
                      ('---+',range(1,5),[(0,0),(1,1),(0,0),(1,1)])]:
    for r,goal in zip(rs,expected):
        cr=samples(H,False); pp=samples(H,True)
        rows=[[row(o,K) for K in cr+pp] for o in orbits(H,r)]
        bs=list(zip(*(basis(H,r,K) for K in cr+pp)))
        ranks=(rank(v[:8] for v in rows),rank(v[8:] for v in rows))
        assert ranks==goal and rank(rows+bs)==rank(bs)==goal[0],(H,r,ranks)
        print(H,'r',r,'orbit sums',len(rows),'ranks cross/pp',ranks,'joint',rank(rows))
        if H=='-+-+' and r==1:
            ex=[A[0,2]**4*B[1,3]**4*channels((A,B))[0] for A,B in pp]
            assert rank([v[8:] for v in rows]+[ex])==2
            print('mixed contact plus iterated cubic rank 2')
# 11. Three-channel contraction by binomial pair multiplicities 1:4:1.
s,t=symbols('s t'); u=-s-t
for r in range(2,13):
    p=expand(sum(x**r*(y*y-4*y*z+z*z) for x,y,z in [(s,t,u),(t,u,s),(u,s,t)]))
    q=expand(sum(x**r*(x*x-6*y*z) for x,y,z in [(s,t,u),(t,u,s),(u,s,t)]))
    assert p==q and p!=0
    if r%2: assert p.coeff(s,1)==(10-r)*t**(r+1)
    else: assert p.subs(s,0)==2*t**(r+2)
    if r==2: assert expand(2*p-(s*s+t*t+u*u)**2)==0
    if r==3: assert expand(2*p+7*(s*s+t*t+u*u)*s*t*u)==0
print('Box r=2..12 polynomial identities, first nonzero soft coefficient OK')
# 12..13. Balanced Laurent path. Degree is extracted from coefficients, no logarithms.
z=symbols('z',nonzero=True)
def path(H,pp):
    a=(2,3); b=(5,1)
    return close(tuple(z*i for i in a),tuple(z*i+j/z for i,j in zip(a,b)),softs(H,pp))
def degree(x):
    x=expand(x)
    if x==0: return None
    d=max(y.as_powers_dict().get(z,0) for y in x.as_ordered_terms())
    assert d%2==0
    return int(d//2)
for H in ('-----','-+-++','-+--+'):
    K=path(H,False); pp=samples(H,True); gr=set()
    for o in orbits(H,0):
        assert all(row(o,P)==0 for P in pp)
        g=degree(row(o,K))
        if g is not None: gr.add(g)
    print(H,'cross degrees',gr,'pp all zero')
    assert gr=={4}
for H,expect in [('----',[[4],[4],[4,6],[6]]),('-+-+',[[4],[5],[5,6]])]:
    for r,goal in enumerate(expect):
        K=path(H,H=='-+-+')
        deg=sorted(degree(x.cancel()) for x in basis(H,r,K))
        print('growth',H,r,deg)
        assert deg==goal
print('SPIN PASS')
