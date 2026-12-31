"""Exact Hilbert dimensions via Adams operations, and independent graph-witness verification."""
from spin import *
import json
from pathlib import Path
from flint import fmpz_mpoly_ctx
# Sym^p tower by cycle recurrence p h_p = sum_r psi^r(V) h_{p-r}.
@cache
def sym(p,N):
    if p==0: return {(0,0):1} if N==0 else {}
    u=defaultdict(int)
    for r in range(1,p+1):
        for j in range(N//r+1):
            prev=sym(p-r,N-r*j)
            for x in range(-j-4,j+5,2):
                for y in range(-j,j+1,2):
                    for (a,b),m in prev.items(): u[a+x*r,b+y*r]+=m
    require(all(m%p==0 for m in u.values()),p,N)
    return {k:m//p for k,m in u.items()}
@cache
def irreps(p,N):
    w=sym(p,N)
    res={}
    for i,j in w:
        if min(i,j)<0: continue
        v=w[i,j]-w.get((i+2,j),0)-w.get((i,j+2),0)+w.get((i+2,j+2),0)
        require(v>=0,p,N,i,j)
        if v: res[i,j]=v
    return res
def dim(w,n,b):
    # Match the tensor product to wedge^i of (1,1) via Clebsch-Gordan
    N=w-2*n
    s=0
    for i,ext in enumerate([[(0,0)],[(1,1)],[(2,0),(0,2)],[(1,1)],[(0,0)]]):
        for j in range(N-i+1):
            B=irreps(b,N-i-j)
            for (p,q),m in irreps(n-b,j).items():
                for x,y in ext:
                    for l in range(abs(p-x),p+x+1,2):
                        for r in range(abs(q-y),q+y+1,2):
                            s+=(-1)**i*m*B.get((r,l),0)
    return s
def coeffs(S,h,graphs,w):
    # Kronecker evaluation. Bound the l1 norm by the largest linear bracket norm^w
    # times the number of oriented assignments. Centered base digits are then exact.
    p=shell(S,0); q=shell(S,1)
    validate(p); validate(q)
    M=max(abs(a)+abs(b-a) for i in [0,1] for l,r in combinations(range(len(h)),2)
          for a,b in [(wedge(p[l][i],p[r][i]),wedge(q[l][i],q[r][i]))])
    B=2*len(routes(tuple(h)))*max(M,1)**w+1
    P=shell(S,B)
    result=[]
    for g in graphs:
        v=graphsum(P,h,g)
        c={}
        for d in range(w-2*len(h)+5-shift(h)):
            rem=(v+B//2)%B-B//2
            c[d+shift(h)]=rem
            v=(v-rem)//B
        require(v==0,h,w)
        result.append(c)
    return result
def upper(w,n,b,graphs,D):
    # Full multivariate expansion at a different fixed hard spinor. Include BOTH
    # opposite-helicity orientations. Soft permutations are dummy-variable renamings.
    t,*X=fmpz_mpoly_ctx.get(tuple('v%d'%i for i in range(2*n-3))).gens()
    P=shell([([a,c],[a,c]) for a,c in zip(X[::2],X[1::2])],t,1)
    rows=[]
    for pair in product([1,-1],repeat=2):
        m=b-pair.count(-1)
        if not 0<=m<=n-2: continue
        h=pair+(-1,)*m+(1,)*(n-2-m)
        mon=defaultdict(lambda:[0]*len(graphs))
        for j,g in enumerate(graphs):
            for e,c in (graphsum(P,h,g)+0*t).terms():
                if e[0]+shift(h)>=D: mon[e][j]=int(c)
        rows+=list(mon.values())
    return rank(rows),len(rows)
def verify(w,n,b):
    A=json.loads(Path(f'evidence/block_{w}_{n}_{b}.json').read_text())
    r=dim(w,n,b); G=A["graphs"]
    require(r==len(G)==A["dim"] and A['mult']==1+(2*b!=n),r,A)
    for g in G: graph_degree(g,n,b,w)
    count=0; cached={}
    ranks={int(k):v for k,v in A['ranks'].items()}
    require(set(ranks)==set(range(3,max(9,w-2*n+6))),ranks)
    require(ranks[4]==r==len(A['mixed']['matrix']),r)
    for cut,M in [(None,A['mixed'])]+[(int(k),v) for k,v in A['witnesses'].items()]:
        matrix(M)
        for (S,h,d),row in zip(M['keys'],M['matrix']):
            require(h.count(-1)==b and all(l==t for l,t in S) and len(h)==n and len(S)==n-2,h)
            require(d>=(cut if cut else 3+(h[0]!=h[1])),d)
            key=repr((S,h))
            if key not in cached: cached[key]=coeffs(S,h,G,w)
            require([cached[key][j][d] for j in M['columns']]==row,w,n,b,d,row)
            count+=1
    ceilings={}
    last=r
    for D,v in sorted(ranks.items()):
        require(0<=v<=last and len(A['witnesses'].get(str(D),{}).get('matrix',[]))==v,D)
        if D>w-2*n+4: require(v==0,D)
        elif v<last:
            ceilings[D]=upper(w,n,b,G,D)
            require(ceilings[D][0]==v,w,n,b,D,ceilings)
        last=v
    print((w,n,b),'dim',r,'d>=n',ranks[n],'d>=4',ranks[4],'rows',count,'ceiling (rank, terms)',ceilings)
    return count,[a*(1+(2*b!=n)) for a in [r,ranks[n],ranks[4] if n<=5 else 0,ranks[4]]]
blocks=rows=0
tot=[0]*4
for w in range(8,19,2):
    vals=[0]*4
    for n in range(4,min(w//2,13-w//2 if w>=16 else 7)+1):
        for b in range(1+n//2):
            c,v=verify(w,n,b); rows+=c; blocks+=1
            vals=[x+y for x,y in zip(vals,v)]
    print('weight',w,'available/base/A/T' if w<=14 else 'partial dimension & restriction sums',vals)
    if w<=14:
        require(vals=={8:[3,3,3,3],10:[7,3,7,7],12:[19,10,12,19],14:[43,24,26,43]}[w],vals)
        tot=[x+y for x,y in zip(tot,vals)]
require((blocks,rows,tot)==(42,323,[72,40,48,72]),blocks,rows,tot)
print('PASS',blocks,'blocks',rows,'growth rows, through 14',tot)
