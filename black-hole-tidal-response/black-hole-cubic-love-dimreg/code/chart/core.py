"""Exact tools: scalars on S^2 as {(a,b,e):fmpq} monomials z^a zb^b w^e (e=0,1; w^2=1-z zb); radial functions fmpq_poly in x."""
from flint import fmpq,fmpq_poly
from functools import lru_cache
X=fmpq_poly([0,1]);P=X*X-1;Z=fmpq_poly([0])
def aadd(f,g,c=1):
    r=dict(f)
    for k,v in g.items():
        t=r.get(k,fmpq(0))+v*c
        if t==0: r.pop(k,None)
        else: r[k]=t
    return r
def ascl(f,c): return {k:v*c for k,v in f.items()} if c!=0 else {}
def amul(f,g):
    r={}
    for (a,b,e),v in f.items():
        for (c,d,h),w in g.items():
            x=v*w
            if e+h<2: k=(a+c,b+d,e+h);r[k]=r.get(k,fmpq(0))+x
            else:
                k=(a+c,b+d,0);r[k]=r.get(k,fmpq(0))+x
                k=(a+c+1,b+d+1,0);r[k]=r.get(k,fmpq(0))-x
    return {k:v for k,v in r.items() if v!=0}
def alap(f):
    r={}
    for (a,b,e),v in f.items():
        D=a+b+e;r[a,b,e]=r.get((a,b,e),fmpq(0))-v*D*(D+1)
        if a and b: r[a-1,b-1,e]=r.get((a-1,b-1,e),fmpq(0))+v*4*a*b
    return {k:v for k,v in r.items() if v!=0}
def adot(f,g): return ascl(aadd(aadd(alap(amul(f,g)),amul(f,alap(g)),-1),amul(g,alap(f)),-1),fmpq(1,2))
def abr(f,g):  # {f,g}/i  (eps^{AB} D_A f D_B g up to orientation, stored /i)
    def pd(f,i):
        r={}
        for k,v in f.items():
            if k[i]:
                q=list(k);q[i]-=1;r[tuple(q)]=v*k[i]
        return r
    w={(0,0,1):fmpq(1)};z={(1,0,0):fmpq(1)};zb={(0,1,0):fmpq(1)}
    fz,fb,fw=[pd(f,i) for i in range(3)];gz,gb,gw=[pd(g,i) for i in range(3)]
    A=aadd(amul(fz,gb),amul(fb,gz),-1);B=aadd(amul(fz,gw),amul(fw,gz),-1);C=aadd(amul(fb,gw),amul(fw,gb),-1)
    return aadd(aadd(ascl(amul(A,w),fmpq(-2)),amul(B,z)),amul(C,zb),-1)
def aavg(f):
    t=fmpq(0)
    for (a,b,e),v in f.items():
        if e==0 and a==b:
            m=fmpq(1)
            for i in range(1,a+1): m=m*i/(fmpq(1,2)+i)
            t+=v*m
    return t
def harm(f):
    out={};cur=dict(f)
    if not f: return out
    for l in range(max(sum(k) for k in f),-1,-1):
        top={k:v for k,v in cur.items() if sum(k)==l}
        if not top: continue
        acc=dict(top);lev=top;dg=l
        while dg>=2:
            nx={}
            for (a,b,e),v in lev.items():
                if a and b: nx[a-1,b-1,e]=nx.get((a-1,b-1,e),fmpq(0))-v*4*a*b/fmpq(l*(l+1)-(dg-2)*(dg-1))
            acc=aadd(acc,nx);lev=nx;dg-=2
        out[l]=acc;cur=aadd(cur,acc,-1)
    assert not cur;return out
@lru_cache(None)
def Yh(l,m):
    am=abs(m);e=(l-am)%2;k=(l-am-e)//2
    return harm({(k+(am if m>0 else 0),k+(am if m<0 else 0),e):fmpq(1)})[l]
@lru_cache(None)
def Leg(l):
    a,b=fmpq_poly([1]),X
    if l==0: return a
    for n in range(1,l): a,b=b,(b*X*(2*n+1)-a*n)/(n+1)
    return b
@lru_cache(None)
def T(l):
    d=Leg(l).derivative().derivative();t=P*d;return t/t[t.degree()]
def integ(q):
    I=q.integral();return I(fmpq(1))-I(fmpq(-1))
def exdiv(n,d):
    q,r=divmod(n,d);assert r==0,'nonpolynomial';return q
@lru_cache(None)
def Nn(n): return integ(T(n)*T(n))
D=lambda f:f.derivative()
LL=lambda l:l*(l+1)
