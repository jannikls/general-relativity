"""Fresh witnesses, flag derivatives by product rule, exact rational row reduction."""
if not __debug__: raise RuntimeError("Certification requires assertions.")
import random, math, ast
from fractions import Fraction as Q
from itertools import product, permutations, combinations as pairs, combinations_with_replacement as cwr
from collections import defaultdict
rng=random.Random(218197)
def require(p):
    if not p:raise RuntimeError('invalid witness')
def vector():return tuple(rng.randint(-6,6) for _ in range(4))
def dot(a,b):return sum(i*j for i,j in zip(a,b))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def times(n,a):return tuple(n*x for x in a)
def eps(p):return (-1)**sum(x>y for x,y in pairs(p,2))
def minor(a):
    return sum(eps(p)*math.prod(row[j] for row,j in zip(a,p)) for p in permutations(range(len(a))))
def perp(a,b,c):
    return tuple((-1)**i*minor([x[:i]+x[i+1:] for x in (a,b,c)]) for i in range(4))
class Basis:
    def __init__(self):self.R={};self.det=1
    def add(self,r):
        v={j:Q(q) for j,q in enumerate(r) if q}
        for j,s in self.R.items():
            f=v.get(j,0)
            if f:
                for k,x in s.items():
                    v[k]=v.get(k,0)-f*x
                    if v[k]==0:del v[k]
        if v:
            j=min(v);f=v[j];self.det*=f
            self.R[j]={k:x/f for k,x in v.items()}
    def rank(self):return len(self.R)
def rank(rows):
    a=Basis()
    for r in rows:a.add(r)
    return a.rank()
def null(P):
    x=tuple(P) if len(P)==6 else tuple(P)+(-P[2],)
    return dot(x[:3],x[3:])==0
def plane(D):
    a=vector();b=vector() if D==6 else (-a[3],-a[2],a[1],a[0])
    def draw():
        t=perp(b,vector(),vector())
        return tuple(a[i]*t[j]-a[j]*t[i] for i,j in [(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)])[:D]
    P=[draw(),draw()]
    return P if rank(P)==2 else plane(D)
def jac(D,planes):
    B=Basis();ranks=[];W=list(pairs(range(D),2))
    require(rank(sum(planes[:3],[]))==D)
    for a,b in planes:
        require(rank([a,b])==2)
        for t in (a,b,plus(a,b)):
            require(null(t))
            mats=[[t[i]*(j==k)-t[j]*(i==k) for i,j in W] for k in range(D)]
            for u,v in cwr(mats,2):
                B.add([u[i]*v[j]+u[j]*v[i] for i,j in cwr(range(len(W)),2)])
        ranks.append(B.rank())
    require(B.rank()*12==D**2*(D**2-1) and B.det.denominator==1)
    print('D',D,'ranks',ranks,'first 3 span',D,'pivot-ordered minor digits',len(str(abs(B.det))),'signed',B.det)
for D in (5,6):
    x=[ast.literal_eval(line.split(' rank')[0].split(' ',4)[4]) for line in open('jacobi.log') if line.startswith('D '+str(D)+' plane ')]
    print('regenerated points');jac(D,x)
    x=[plane(D) for _ in range(D-1)]
    print('fresh points',x);jac(D,x)
def graphbasis(m):
    # Enumerate row multisets directly with capacities, quotient by relabeling.
    V=range(m);left=[2]*m;allg=set()
    def fill(i,g):
        if i==m:allg.add(g);return
        for j,k in cwr([v for v in V if v!=i and left[v]],2):
            if k==j and left[k]<2:continue
            left[j]-=1;left[k]-=1
            fill(i+1,g+((i,j),(i,k)))
            left[j]+=1;left[k]+=1
    fill(0,())
    out=[]
    while allg:
        rep=min(allg)
        o={tuple(sorted((p[i],p[j]) for i,j in rep)) for p in permutations(V)}
        require(o<=allg);allg-=o;out.append(o)
    return out
def flags(m):
    V=range(m);orb=graphbasis(m);F=Basis();A=Basis();C=Basis()
    def evaluate(a,b,s=None):
        X=[[dot(u,v) for v in a] for u in b]
        require(all(X[i][i]==0 for i in V))
        if s is None:return [sum(math.prod(X[i][j] for i,j in g) for g in o) for o in orb]
        require(X[1][0]==X[0][1]==0)
        # δb0=b0(a_s)b_s and δa0=-b_s(a0)a_s.
        def term(g):
            y=1;dy=0
            for i,j in g:
                dx=(i==0)*X[0][s]*X[s][j]-(j==0)*X[i][s]*X[s][0]
                dy=y*dx+dy*X[i][j];y*=X[i][j]
            return dy
        return [sum(map(term,o)) for o in orb]
    for _ in range(24):
        a=[vector() for i in V];b=[perp(x,vector(),vector()) for x in a]
        F.add(evaluate(a,b))
        b[:2]=[perp(a[0],a[1],vector()) for k in range(2)]
        r=evaluate(a,b);A.add(r);C.add(r)
        for s in range(2,m):C.add(evaluate(a,b,s))
    rel=[]
    if m==5:
        for cyclic in (True,False):
            r=[]
            for o in orb:
                coeff=set()
                for g in o:
                    # remove one perfect matching and test the residual cycle type.
                    c=0
                    for p in permutations(V):
                        if not all(e in g for e in enumerate(p)):continue
                        v=list(g)
                        for e in enumerate(p):v.remove(e)
                        q=dict(v)
                        if all(q[q[j]]!=j for j in V)==cyclic:c+=eps(p)
                    coeff.add(c)
                require(len(coeff)==1);r.append(coeff.pop())
            rel.append(r)
        require(rank(rel)==2)
    print('m',m,'orbits',len(orb),'monomials',sum(map(len,orb)),'free, meeting, combined',F.rank(),A.rank(),C.rank(),'relations',rel)
    require(C.rank()==F.rank()==len(orb)-len(rel))
flags(4);flags(5)
