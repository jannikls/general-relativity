"""Exact integer transverse arcs and raw unipotent shifts. Deliberately omit Bose symmetry."""

def require(ok, detail="certificate check failed"):
    if not ok:
        raise ValueError(detail)

from itertools import combinations
from functools import lru_cache
from math import prod
from random import Random
import sys
rng=Random(int(sys.argv[1]))
primes=(0,1000003,1000033,1000037)
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def add(x,z,y):return [a+z*b for a,b in zip(x,y)]
def kin(m,z):
    # angles 2,3 stay independent. The determinant of legs 0,1 is exactly z.
    L=[[1,1],[2,2+z],[1,0],[0,1]]+[[1,j] for j in range(5,m+1)]
    R=[v[:] for v in dots]
    for i in range(2):
        R[2+i]=[-sum(L[j][i]*R[j][k] for j in range(m) if j not in (2,3)) for k in range(2)]
    require(det(L[0],L[1])==z)
    require(all(sum(a[i]*b[j] for a,b in zip(L,R))==0 for i in range(2) for j in range(2)))
    return L,R
def curve(z):
    L,R=kin(m,1)
    L[0]=add(L[0],z,L[1]);R[1]=add(R[1],-z,R[0])
    return L,R
@lru_cache(None)
def fill(v):
    if max(v)==0:return ()
    i=v.index(max(v))
    for j in range(len(v)):
        if j==i or not v[j] or {i,j}=={0,1}:continue
        w=list(v);w[i]-=1;w[j]-=1
        g=fill(tuple(w))
        if g is not None:return ((i,j),)+g
def fit(values):
    # Triangular Newton differences. Exact monomial coefficients, including zeros.
    y=values[:];ans=[0]*len(y);u=[1];f=1;d=0
    while y:
        q,r=divmod(y[0],f);require(not r)
        for i,b in enumerate(u):ans[i]+=q*b
        y=[b-a for a,b in zip(y,y[1:])]
        u=[a-d*b for a,b in zip([0]+u,u+[0])]
        d+=1;f*=d
    return ans
def orders(co,p):
    nz=[i for i,c in enumerate(co) if (c%p if p else c)]
    require(nz)
    return min(nz),max(nz)
def angle(L,g):return prod(det(L[i],L[j]) for i,j in g)
def eval_same(t,g,r):
    l,u=t
    return angle(l,g)*(det(l[0],l[1])*det(u[0],u[1]))**r
def cycle(v,T):return prod(det(T[i],T[j])**2 for i,j in zip(v,v[1:]+v[:1]))
def mixed(t,A,B,r):
    L,R=t
    return cycle(A,L)*cycle(B,R)*(det(L[0],L[2])*det(R[0],R[2]))**r
for m in range(4,9):
    for trial in range(50):
        dots=[[rng.randint(-90,90),rng.randint(-90,90)] for _ in range(m)]
        if all(det(R[i],R[j]) and all(det(R[i],R[j])%p for p in primes[1:])
               for z in (0,1) for L,R in [kin(m,z)] for i,j in combinations(range(m),2)
               if z or (i,j)==(0,1)):break
    else:raise ArithmeticError("degenerate samples")
    if m==4:
        _,R=kin(m,0)
        require(det(R[2],R[3])==0)
    boundary=[kin(m,z) for z in range(20)]
    shear=[curve(z) for z in range(20)]
    a=b=0
    for k in range(5):
        g=((0,1),)*k+fill((4-k,4-k)+(4,)*(m-2))
        for r in (0,1,3,7):
            H=fit([eval_same(t,g,r) for t in shear])
            D=fit([eval_same(t,g,r) for t in boundary])
            for p in primes:
                require(orders(H,p)[1]==4-k)
                require(orders(D,p)[0]==k+r)
            a+=1
    for h in range(2,m-1):
        A=[0]+list(range(2,h+1));B=[1]+list(range(h+1,m))
        for r in (0,1,3,7):
            H=fit([mixed(t,A,B,r) for t in shear])
            for p in primes:require(orders(H,p)[1]-4==4+r)
            b+=1
    print(m,a,'transverse and equal-pair checks',b,'opposite checks')
    if m==5:
        g=list(combinations(range(m),2))
        for i,j in g:
            L,R=kin(m,1);u=L[:];u[i],u[j]=u[j],u[i]
            require(angle(u,g)==-angle(L,g)!=0)
            vs=[]
            for z in range(8):
                t=L[:];t[i]=add(L[i],z,L[j]);vs.append(angle(t,g))
            for p in primes:require(orders(fit(vs),p)[1]==3)
        print('all 10 alternating swaps reverse sign and have degree 3')
print('OK over Z and mod',*primes[1:])
