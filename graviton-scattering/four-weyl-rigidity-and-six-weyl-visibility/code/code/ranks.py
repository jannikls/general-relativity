"""Fresh character count, bracket basis and hard growth minors. Integer arithmetic throughout."""
if not __debug__:
    raise SystemExit("disabled assertions: remove -O, -OO or PYTHONOPTIMIZE")
from itertools import product, permutations, combinations
from functools import lru_cache
from collections import Counter, defaultdict
from math import gcd,prod
import json, random, sys

# Symmetric algebra on a chiral curvature tower, labelled by number, derivatives, SU(2) weights.
@lru_cache(None)
def character(n,N):
    tab=Counter({(0,0,0,0):1})
    for r in range(N+1):
        for i,j in product(range(-4-r,5+r,2),range(-r,r+1,2)):
            for (p,s,x,y),m in list(tab.items()):
                for t in range(1,n-p+1):
                    if s+r*t>N: break
                    tab[p+t,s+r*t,x+i*t,y+j*t]+=m
    out=defaultdict(Counter)
    for (p,s,x,y),m in tab.items():
        out[p,s][x,y]=m
    return out

def count(n,b,N):
    t=character(n,N)
    vec=[(1,1),(1,-1),(-1,1),(-1,-1)]
    z=0
    for j in range(min(4,N)+1):
        for wedge in combinations(vec,j):
            x=sum(v[0] for v in wedge); y=sum(v[1] for v in wedge)
            for s in range(N-j+1):
                right=t[b,N-j-s]
                for (u,v),m in t[n-b,s].items():
                    f,g=-v-y,-u-x
                    z+=(-1)**j*m*(right[f,g]-right[f+2,g]-right[f,g+2]+right[f+2,g+2])
    return z

class Space:
    def __init__(self):
        self.rows={}; self.raw=[]; self.keys=[]
    def add(self,r,key=None):
        v=list(r)
        for i,u in self.rows.items():
            if v[i]:
                v=[u[i]*x-v[i]*y for x,y in zip(v,u)]
                g=gcd(*v)
                if g>1: v=[x//g for x in v]
        if not any(v): return False
        self.rows[next(i for i,x in enumerate(v) if x)]=v
        self.raw.append(list(r)); self.keys.append(key)
        return True
    def __len__(self): return len(self.rows)
    def minor(self):
        return [[r[i] for i in self.rows] for r in self.raw]

def det(A):
    B=[r[:] for r in A]; d=1; sign=1
    for i in range(len(B)):
        if not B[i][i]:
            p=next((j for j in range(i+1,len(B)) if B[j][i]),None)
            if p is None: return 0
            B[i],B[p]=B[p],B[i]; sign=-sign
        for j in range(i+1,len(B)):
            for k in range(i+1,len(B)):
                x=B[i][i]*B[j][k]-B[i][k]*B[j][i]
                assert x%d==0
                B[j][k]=x//d
        d=B[i][i]
    return sign*d

def bracket(x,y): return x[0]*y[1]-x[1]*y[0]
def close(S,k):
    # Two hard spinor pairs. Sum of momentum matrices is zero identically in k.
    u,v=([-sum(l[j]*t[i] for l,t in S) for i in (0,1)] for j in (0,1))
    return [((1,0),(u[0]-k*v[0],u[1]-k*v[1])),((k,1),v)]+S

def tables(L):
    n=len(L)
    return [bracket(x[s],y[s]) for s in range(2) for x in L for y in L]

def evaluate(B,L):
    T=tables(L)
    return [sum(c*prod(T[i] for i in mon) for mon,c in orbit) for orbit in B]

def pairing(deg,rng):
    # Random loopless stub pairing, followed by exact independence tests.
    d=list(deg); edges=[]
    while sum(d):
        i=rng.choice([i for i,x in enumerate(d) if x==max(d)])
        opts=[j for j,x in enumerate(d) if j!=i and x]
        if not opts: return None
        j=rng.choice(opts); edges.append((min(i,j),max(i,j))); d[i]-=1; d[j]-=1
    return sorted(edges)

@lru_cache(None)
def perms(n,b):
    return [p+q for p in permutations(range(n-b)) for q in permutations(range(n-b,n))]

def orbit(n,b,edges):
    C=Counter()
    for p in perms(n,b):
        m=[]; sign=1
        for s,i,j in edges:
            x,y=p[i],p[j]
            if x>y: sign=-sign; x,y=y,x
            m.append((s*n+x)*n+y)
        C[tuple(sorted(m))]+=sign
    return tuple((mon,c) for mon,c in sorted(C.items()) if c)

def spin(rng):
    while True:
        t=(rng.randint(-6,6),rng.randint(-6,6))
        if any(t): return t

def basis(n,b,N,r,rng):
    B=[]; reps=[]; space=Space(); seen=set()
    if not r: return B,reps,space
    points=[close([(spin(rng),spin(rng)) for j in range(n-2)],rng.randint(-7,7)) for _ in range(r+6)]
    for trial in range(30000):
        a=n-b; R=Counter(rng.randrange(n) for _ in range(N))
        G=pairing([R[i]+4*(i<a) for i in range(n)],rng)
        H=pairing([R[i]+4*(i>=a) for i in range(n)],rng)
        if G is None or H is None: continue
        e=[(0,*x) for x in G]+[(1,*x) for x in H]
        o=orbit(n,b,e)
        if not o or o[0][0] in seen: continue
        seen.add(o[0][0])
        if space.add([evaluate([o],L)[0] for L in points]):
            B.append(o); reps.append(e)
            if len(B)==r: return B,reps,space
    raise ArithmeticError((n,b,N,r,len(B)))

def order(hs): return sorted(range(len(hs)),key=lambda i:-hs[i])
def values(B,legs,hs): return evaluate(B,[legs[i] for i in order(hs)])
def offset(hs): return 2*(hs[0]-hs[1])

def patterns(n,b):
    for p in (2,1,0):
        m=n-b-p
        if 0<=m<=n-2: yield (1,)*p+(-1,)*(2-p)+(1,)*m+(-1,)*(n-2-m)

def stat(rng,m):
    return [(v,v) for v in (spin(rng) for _ in range(m))]

def coeffs(B,S,hs):
    from flint import fmpz_poly
    k=fmpz_poly([0,1]); pol=[p+0*k for p in values(B,close(S,k),hs)]
    for j in range(max((p.degree() for p in pol),default=-1),-1,-1):
        row=[int(p[j]) for p in pol]
        if any(row): yield j+offset(hs), row

def proof_upper(B,n,b,D,rank):
    # All soft spinors indeterminate on the full stationary chart. Keep whole polynomials.
    from flint import fmpz_mpoly_ctx
    ctx=fmpz_mpoly_ctx.get(tuple(['k']+['s'+str(i) for i in range(2*n-4)]))
    k,*s=ctx.gens()
    S=[(v,v) for v in zip(s[::2],s[1::2])]
    H=Space(); terms=0
    for hs in patterns(n,b):
        rows=defaultdict(lambda:[0]*len(B))
        for i,p in enumerate(values(B,close(S,k),hs)):
            for exp,c in (p+0*k).terms():
                if exp[0]+offset(hs)>=D: rows[exp][i]=int(c)
        terms+=len(rows)
        for v in rows.values(): H.add(v)
    assert len(H)==rank,(n,b,D,len(H),rank)
    return terms

def certificate(R):
    m=R.minor(); d=det(m); assert d
    return dict(columns=list(R.rows),keys=R.keys,matrix=m,det=d)

def run(w,n,b):
    N=w-2*n; r=count(n,b,N)
    rng=random.Random(w*1000+n*10+b)
    B,reps,gen=basis(n,b,N,r,rng)
    ranks={D:Space() for D in range(3,max(9,N+6))}
    mixed=Space()
    for sample in range(2*r+7 if r else 0):
        S=stat(rng,n-2)
        for hs in patterns(n,b):
            for d,row in coeffs(B,S,hs):
                key=[S,hs,d]
                if d>(2 if hs[0]==hs[1] else 3): mixed.add(row,key)
                for D,H in ranks.items():
                    if d>=D: H.add(row,key)
    assert len(mixed)==r==len(ranks[4])
    assert not any(len(H) for D,H in ranks.items() if D>4+N)
    # Certify deficient thresholds symbolically, starting at each rank drop.
    checks={}
    for D,H in ranks.items():
        if D>4+N or len(H)==r: continue
        if len(ranks[D-1])==len(H): continue
        checks[D]=proof_upper(B,n,b,D,len(H))
    report=dict(w=w,n=n,b=b,dim=r,mult=1 if n==2*b else 2,graphs=reps,
                generic=certificate(gen),mixed=certificate(mixed),upper=checks,
                ranks={D:len(H) for D,H in ranks.items()},
                witnesses={D:certificate(H) for D,H in ranks.items() if len(H)})
    print(w,n,b,r,report['ranks'],checks,flush=True)
    with open(f'evidence/block_{w}_{n}_{b}.json','w') as f: json.dump(report,f,separators=(',',':'))
def blocks():
    for w in range(8,19,2):
        for n in range(4,1+(w//2 if w<16 else 5 if w==16 else 4)):
            for b in range(n//2+1): yield w,n,b
if __name__=='__main__':
    if len(sys.argv)>1: run(*map(int,sys.argv[1:]))
    else:
        for t in blocks(): print(*t)
