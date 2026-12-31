"""Generate new, fully symmetrized spinor bases. No modular operations."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from itertools import permutations, product, combinations
from collections import Counter,defaultdict
from functools import lru_cache
from math import gcd,lcm,prod
from random import Random
import sys,json
from fractions import Fraction as Q
from flint import fmpz_poly

# Newton recurrence m Sym^m(V) = sum_{j=1}^m psi_j(V) Sym^{m-j}(V).
@lru_cache(None)
def symmetric(m,r):
    if not m: return {(0,0):1} if r==0 else {}
    c=Counter()
    for j in range(1,m+1):
        for d in range(r//j+1):
            old=symmetric(m-j,r-j*d)
            for x in range(-d-4,d+5,2):
                for y in range(-d,d+1,2):
                    for (u,v),z in old.items(): c[u+j*x,v+j*y]+=z
    assert all(v%m==0 for v in c.values())
    return {k:v//m for k,v in c.items()}
def dimension(a,b,N):
    total=0
    for r in range(min(4,N)+1):
        for W in combinations(list(product((-1,1),repeat=2)),r):
            x=sum(i for i,j in W); y=sum(j for i,j in W)
            for d in range(N-r+1):
                B=symmetric(b,d)
                for (i,j),v in symmetric(a,N-r-d).items():
                    u,t=-j-y,-i-x
                    total+=(-1)**r*v*(B.get((u,t),0)+B.get((u+2,t+2),0)-B.get((u+2,t),0)-B.get((u,t+2),0))
    return total

class Rows:
    def __init__(self):
        self.piv=[]; self.basis=[]; self.rows=[]; self.labels=[]
    def __len__(self): return len(self.rows)
    def add(self,r,label=None):
        x=list(r)
        for i,b in zip(self.piv,self.basis):
            if x[i]:
                x=[u*b[i]-x[i]*v for u,v in zip(x,b)]
                g=gcd(*x)
                if g: x=[u//g for u in x]
        if not any(x): return
        i=next(i for i,v in enumerate(x) if v)
        self.piv.append(i); self.basis.append(x); self.rows.append(list(r)); self.labels.append(label)
        return True
    def null(self,n):
        for j in range(n):
            if j in self.piv: continue
            x=[Q(0)]*n; x[j]=Q(1)
            for i,b in reversed(list(zip(self.piv,self.basis))):
                x[i]=-sum(a*c for a,c in zip(x,b))/b[i]
            D=lcm(*(q.denominator for q in x))
            yield [int(q*D) for q in x]
    def pack(self):
        return [self.labels,self.piv,self.rows]

def spin(rng):
    while True:
        t=tuple(rng.randint(-5,5) for i in range(2))
        if any(t): return t
def soft(rng,m,sta):
    l=[spin(rng) for i in range(m)]
    return list(zip(l,l if sta else [spin(rng) for i in range(m)]))
def legs(S,k):
    A,B=[tuple(-sum(l[j]*r[i] for l,r in S) for i in range(2)) for j in range(2)]
    return [((1,0),(A[0]-k*B[0],A[1]-k*B[1])),((k,1),B)]+S
def wedge(x,y): return x[0]*y[1]-x[1]*y[0]
@lru_cache(None)
def group(n,a):
    return [p+q for p in permutations(range(a)) for q in permutations(range(a,n))]
def sym(g,n,a):
    C=Counter()
    for p in group(n,a):
        edges=[]; sign=1
        for t,i,j in g:
            x,y=p[i],p[j]
            if x>y: x,y=y,x; sign=-sign
            edges.append((t*n+x)*n+y)
        C[tuple(sorted(edges))]+=sign
    return [(e,m) for e,m in sorted(C.items()) if m]
def evaluate(B,L):
    tbl=[wedge(l[t],r[t]) for t in (0,1) for l in L for r in L]
    return [sum(c*prod(tbl[i] for i in edges) for edges,c in o) for o in B]
def graph(n,a,N,rng):
    d=Counter(rng.choices(range(n),k=N)); e=[]
    for t in (0,1):
        stubs=[i for i in range(n) for _ in range(d[i]+4*((i>=a)==t))]
        rng.shuffle(stubs)
        while stubs:
            i=stubs.pop()
            j=next((k for k,x in enumerate(stubs) if x!=i),None)
            if j is None: return
            e.append((t,i,stubs.pop(j)))
    return e
def search(n,a,N,r,rng):
    P=[(soft(rng,n-2,False),rng.randrange(-5,6)) for j in range(r+4)]
    B=[]; G=[]; R=Rows(); seen=set()
    if r:
        for i in range(200000):
            g=graph(n,a,N,rng)
            if not g: continue
            o=sym(g,n,a)
            if not o or o[0][0] in seen: continue
            seen.add(o[0][0])
            if R.add([evaluate([o],legs(S,k))[0] for S,k in P]):
                G.append(g); B.append(o)
                if len(B)==r: break
    assert len(B)==r,(n,a,N,r,len(B))
    return G,B,[P,R.piv,R.rows]
def hard(n,a):
    for h,j in product((1,-1),repeat=2):
        m=a-(h==1)-(j==1)
        if 0<=m<=n-2: yield (h,j)+(1,)*m+(-1,)*(n-2-m)
def response(S,k,h,B):
    L=legs(S,k)
    return evaluate(B,[L[i] for i in sorted(range(len(h)),key=lambda i:-h[i])])
def upper(B,n,a,D,null,sta):
    # Prove every alleged null vector as a formal identity on the whole soft chart.
    from flint import fmpz_mpoly_ctx
    ctx=fmpz_mpoly_ctx.get(tuple(['k']+['x%d'%i for i in range((2 if sta else 4)*(n-2))]))
    k,*xs=ctx.gens()
    L=list(zip(xs[::2],xs[1::2]))
    S=list(zip(L[:n-2],L[:n-2] if sta else L[n-2:]))
    cnt=0
    for h in hard(n,a):
        # combine repeated graph orbits first
        for v in null:
            C=Counter()
            for u,o in zip(v,B):
                for m,c in o: C[m]+=u*c
            p=response(S,k,h,[[(m,c) for m,c in C.items() if c]])[0]+0*k
            for exp,c in p.terms():
                cnt+=1
                assert exp[0]+2*(h[0]-h[1])<D,(h,D,v,exp,c)
    return cnt
def run(w,n,b):
    a=n-b; N=w-2*n; r=dimension(a,b,N)
    rng=Random(11190000+100*w+10*n+b)
    G,B,base=search(n,a,N,r,rng)
    cuts=sorted({4,n,(w-2)//4+2})
    result=dict(w=w,n=n,b=b,r=r,G=G,independent=base,cuts={})
    k=fmpz_poly([0,1])
    for sta in ([True,False] if (n==6 or (n==5 and w==14 and b==0)) else [True]):
        spaces={D:Rows() for D in cuts}
        for z in range(3*r+6 if r else 0):
            S=soft(rng,n-2,sta)
            for h in hard(n,a):
                pol=[p+0*k for p in response(S,k,h,B)]
                off=2*(h[0]-h[1])
                for i in range(max(p.degree() for p in pol),-1,-1):
                    v=[int(p[i]) for p in pol]
                    if any(v): assert i+off<=N+4
                    for D,R in spaces.items():
                        if i+off>=D and len(R)<r: R.add(v,[S,h,i+off])
        label='stat' if sta else 'free'
        for D,R in spaces.items():
            null=list(R.null(r)); cnt=None
            if null and D<=N+4: cnt=upper(B,n,a,D,null,sta)
            result['cuts'][label+str(D)]=[R.pack(),null,cnt]
            if D==4: assert len(R)==r
    with open(f'evidence/block_{w}_{n}_{b}.json','w') as f: json.dump(result,f,separators=(',',':'))
    print(w,n,b,r,' '.join('%s=%d'%(k,len(v[0][1])) for k,v in result['cuts'].items()),flush=True)
def blocks():
    for w in range(8,17,2):
        for n in range(4,1+(w//2 if w<16 else 5)):
            for b in range(n//2+1): yield w,n,b
if __name__=='__main__':
    if len(sys.argv)>1: run(*map(int,sys.argv[1:]))
    else:
        for t in blocks(): print(*t)
