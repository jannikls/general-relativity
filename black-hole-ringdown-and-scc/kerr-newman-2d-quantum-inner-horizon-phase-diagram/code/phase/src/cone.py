"""Independent coefficient derivation and sign bisections. Rational brackets for both variables."""
from fractions import Fraction as Q
from math import comb
from flint import ctx,arb,fmpq
import platform

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

ctx.threads=1
def fq(t):return fmpq(t.numerator,t.denominator)
def moment(j):
    require(j>0 and j%2==1)
    return abs(Q(str(fmpq.bernoulli(j+1))))/(2*j+2)
def integrate(n,k,l,mix=False):
    # x^k (x+m a)^n ; subtract the step for x<0 by elementary expansion
    out=[Q(0)]*11
    for m in range(0,l+1):
        wt=4-m*m if mix else 1
        for j in range(n+1):
            factor=wt*comb(n,j)*m**j
            if j%2==0:
                out[j]-=factor*(2 if m else 1)*moment(k+n-j)
            out[n+k+1]-=Q(factor*(-m)**(k+n+1-j),k+n+1-j)
    return out
def vector(terms):
    v=[Q(0)]*11
    for c,n,k,l,rot in terms:
        for i,value in enumerate(integrate(n,k,l,rot)):
            if value:v[i+2*rot]+=c*value/9
    require(not any(v[1::2]))
    return v[::2]
di=vector([(4,3,2,1,0),(5,3,4,1,0),(1,3,6,1,0)])
qu=vector([(1,5,2,2,0),(1,5,4,2,0)])
mx=vector([(1,3,2,1,1),(1,3,4,1,1)])
f=list(map(sum,zip(di,qu,mx)))
print("Architecture",platform.machine())
for name,line in zip(('D','Q','M','F'),(di,qu,mx,f)):print(name,*line)
require(f==list(map(Q,'-59/5544 -223/3240 -1457/11340 1/135 671/3780 52/567'.split())))
print('C2',f[1]-4*f[0])
def horner(v,t):
    y=0
    for coef in v[::-1]:y=y*t+coef
    return y
def isolate(v,ratio=False):
    u,r=Q(0),Q(1)
    co=[arb(fq(x)) for x in v]
    def fn(x):
        y=x*x
        if not ratio:return horner(co,y)
        return sum(c*y**i*(1-y)**(5-i) for i,c in enumerate(co))
    require(fn(arb(0))<0<fn(arb(1)))
    for _ in range(ctx.prec-20):
        mid=(u+r)/2
        t=fn(arb(fq(mid)))
        if t<0:u=mid
        elif t>0:r=mid
        else:raise ArithmeticError('undecided sign')
    scale=10**54
    k=int(u*scale)
    require(int(r*scale)==k)
    lb=arb(fq(Q(k,scale)));ub=arb(fq(Q(k+1,scale)))
    require(fn(lb)<0<fn(ub))
    print('decimal bracket',k,k+1,'/ 10^54 signs',fn(lb).str(10),fn(ub).str(10))
    return arb(fq(u)).union(arb(fq(r)))
for bits in (256,512):
    ctx.prec=bits
    print('precision',bits)
    a=isolate(f);lam=isolate(f,True)
    require(lam.overlaps(a/(1+a*a).sqrt()))
    print('alpha',a.str(63),'lambda',lam.str(63))
    g=[j*c for j,c in enumerate(f) if j]
    t=isolate(g)
    print('min alpha',t.str(24),'F',horner([arb(fq(c)) for c in f],t*t).str(24))
    print('unmixed lambda',isolate([c-b for c,b in zip(f,mx)],True).str(24))
