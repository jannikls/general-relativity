"""Find a full rational contact basis by a lower bound saturated against
the character upper bound. Restrict its polynomials, not just sample values.
Requires python-flint 0.9 and SymPy."""
from count import hilbert
from flint import fmpz_mpoly_ctx
from itertools import permutations, product, combinations
from collections import Counter,defaultdict
from random import Random
from math import comb
from sympy import Matrix
import json
rand=Random(31871)
def spin():return (rand.randrange(-9,10),rand.randrange(-9,10))
def bracket(x,y):return x[0]*y[1]-x[1]*y[0]
def close(l,t,i,j):
    # l_i,l_j are the coordinate axes
    for b,h in enumerate((i,j)):
        t[h]=tuple(-sum(l[q][b]*t[q][c] for q in range(len(t)) if q not in (i,j)) for c in (0,1))
def generic(n):
    l=[(1,0),(0,1)]+[spin() for i in range(n-2)]; t=[spin() for i in range(n)]
    close(l,t,0,1)
    return l,t
def make_edges(d):
    # Pair spinor slots, taking the fullest remaining leg first.
    if max(d)*2>sum(d):return None
    e=[]
    while sum(d):
        i=max(range(len(d)),key=lambda j:d[j])
        j=rand.choice([j for j in range(len(d)) if j!=i and d[j]])
        d[i]-=1;d[j]-=1
        if max(d)*2>sum(d):return None
        e.append((i,j))
    return e
def candidate(a,b,N,group):
    k=[0]*(a+b)
    for _ in range(N):k[rand.randrange(a+b)]+=1
    E=make_edges([v+4*(i<a) for i,v in enumerate(k)])
    F=make_edges([v+4*(i>=a) for i,v in enumerate(k)])
    if E is None or F is None:return
    orbit=Counter()
    for p in group:
        perm=[(z,p[i],p[j]) for z,L in enumerate((E,F)) for i,j in L]
        orbit[tuple(sorted((z,min(i,j),max(i,j)) for z,i,j in perm))]+=(-1)**sum(i>j for z,i,j in perm)
    orbit={l:c for l,c in orbit.items() if c}
    if orbit:return (E,F),[(list(Counter(l).items()),c) for l,c in orbit.items()]
def evaluate(F,pt):
    l,t=pt
    assert all(sum(a[i]*b[j] for a,b in zip(l,t))==0 for i in range(2) for j in range(2))
    cache={(z,i,j):bracket(W[i],W[j]) for z,W in enumerate(pt) for i,j in combinations(range(len(l)),2)}
    total=0
    for e,c in F:
        for ij,k in e:
            v=cache[ij]
            if not v:break
            c*=v**k
        else:total+=c
    return total
def basis(a,b,N,dim):
    pts=[generic(a+b) for _ in range(dim+3)]
    group=[p+q for p,q in product(permutations(range(a)),permutations(range(a,a+b)))]
    B=[];E=[];cols=[]
    for _ in range(6000):
        trial=candidate(a,b,N,group)
        if trial is None:continue
        edge,F=trial
        col=[evaluate(F,p) for p in pts]
        if Matrix(cols+[col]).rank()>len(B):
            B.append(F);E.append(edge);cols.append(col)
            if len(B)==dim:
                sel=Matrix(cols).rref()[1]
                minor=Matrix(cols)[:,list(sel)].det()
                assert minor
                return B,dict(genericRows=[[col[j] for col in cols] for j in sel],edges=E,points=[pts[j] for j in sel],minor=str(minor))
    raise RuntimeError((a,b,N,len(B)))
ctx=fmpz_mpoly_ctx.get(tuple('s'+str(i) for i in range(18)))
def charts(a,b,i,j):
    n=a+b
    A=[q for q in range(a) if q not in (i,j)];B=[q for q in range(a,n) if q not in (i,j)]
    for name in ['angle','square','zero','plane']:
        g=iter(ctx.gens())
        def v():return (next(g),next(g))
        l=[None]*n;t=[None]*n
        for q in A:l[q]=(1,1);t[q]=v()
        for q in B:l[q]=v();t[q]=(1,1)
        if name in ['angle','square']:
            u,w=(l,t) if name=='angle' else (t,l)
            u[i]=(1,0);u[j]=(0,1)
            close(u,w,i,j)
        else:
            c=next(g) if A and B else 0
            for ids,arr,sg in [(A,t,1),(B,l,-1)]:
                if not ids:continue
                if name=='plane':
                    for q in ids[:-1]:arr[q]=(next(g),)*2
                arr[ids[-1]]=tuple(sg*c-sum(arr[q][k] for q in ids[:-1]) for k in (0,1))
            l[i]=l[j]=v();t[i]=v();t[j]=tuple(-u for u in t[i])
        yield name,(l,t)
def coeffrank(polys,d):
    rows=set()
    for row in polys:
        values=defaultdict(lambda:[0]*d)
        for j,F in enumerate(row):
            for e,c in (ctx.constant(0)+F).to_dict().items():values[e][j]=int(c)
        rows.update(map(tuple,values.values()))
    if not rows:return 0,0,[]
    M=Matrix(sorted(rows))
    return M.rank(),len(rows),M.tolist()
def shift(pt,i,j,z):
    l,t=map(list,pt)
    l[j]=tuple(x+z*y for x,y in zip(l[j],l[i]))
    t[i]=tuple(x-z*y for x,y in zip(t[i],t[j]))
    return l,t
def hardrank(a,b,B):
    # Mixed BCFW shift has d >=4 for the entire nonzero space.
    # Same chirality: use third differences (every polynomial of degree <=2 dies).
    if b:return len(B),[]
    rows=[]
    for _ in range(len(B)+4):
        p=generic(a+b)
        rows.append([sum((-1)**k*comb(3,k)*evaluate(F,shift(p,0,1,k)) for k in range(4)) for F in B])
        if Matrix(rows).rank()==len(B):break
    return Matrix(rows).rank(),rows
def main():
    report={}
    for w in range(8,15,2):
        totals=[0]*4
        for n in range(4,w//2+1):
            N=w-2*n
            for b,terms in hilbert(n,N):
                dim=sum(terms);a=n-b
                if not dim:continue
                basisF,cert=basis(a,b,N,dim)
                allp=[];pl=[]
                for i,j in [(0,1)]+([(0,a)] if b else [])+([(a,a+1)] if b>1 else []):
                    for name,pt in charts(a,b,i,j):
                        row=[evaluate(F,pt) for F in basisF]
                        allp.append(row)
                        if name=='plane':pl.append(row)
                vp,nrows,pr=coeffrank(allp,dim);vl,_,lr=coeffrank(pl,dim)
                hd,hr=hardrank(a,b,basisF)
                assert hd==dim
                vals=[dim,vp,vl,hd]
                print((w,a,b,N),vals,'distinct nonzero coefficient rows',nrows,flush=True)
                cert.update(ranks=vals,euler=terms,ppRows=pr,planeRows=lr,hardRows=hr)
                report[str((w,a,b,N))]=cert
                totals=[x+(1+(a!=b))*y for x,y in zip(totals,vals)]
        print(w,'total / pp / plane / hard >2',totals,flush=True)
        assert totals=={8:[3,3,3,3],10:[7,1,1,7],12:[19,6,3,19],14:[43,8,1,43]}[w]
    open('logs/contact.json','w').write(json.dumps(report,indent=1,default=int)+'\n')
if __name__=='__main__':main()
