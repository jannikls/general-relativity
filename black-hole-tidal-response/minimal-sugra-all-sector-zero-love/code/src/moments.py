"""Hadamard finite part moments, Q-span of 1, log(2), pi^2. No quadrature."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from flint import fmpq as Q, arb, arb_mat, ctx
from math import factorial as fac,comb
from functools import lru_cache as cache
def prod(seq):
    v=Q(1)
    for x in seq:v*=x
    return v
@cache(None)
def oddsum(a,p):
    # sum (j+a/2)^(-p) starting at zero; subtract common p=1 divergence
    return (1 if a<1 else -1)*sum((Q(2,i)**p for i in range(min(1,a),max(1,a),2)),Q(0))
@cache(None)
def base(n,k,u,h):
    assert k%2==0 and u>=0
    k//=2
    if h==0:return (Q(0) if n==-1 else -2*sum((Q((-1)**i*comb(u,i),2*k+2*i+1) for i in range(u+1)),Q(0))/(n+1)),Q(0),Q(0)
    # central binomial * beta(j+u+1,k+1/2)/(2j-n-1)
    c=Q(fac(2*k),2*4**k*fac(k))
    roots=list(range(1,2*(u+k)+2,2))+[-n-1]
    aa=bb=ll=total=Q(0)
    skip=(n+1)//2 if n%2 and n>=-1 else -1
    for a in set(roots):
        num=[Q(2*i-a,2) for i in range(1,u+1)]
        den=[Q(i-a,2) for i in roots if i!=a]
        z=c*prod(num)/prod(den)
        if roots.count(a)==2:
            bb+=z/2
            aa+=z*oddsum(a,2)
            z*=sum((1/i for i in num),Q(0))-sum((1/i for i in den),Q(0))
        total+=z
        if a%2:
            aa+=z*oddsum(a,1)
            if skip>=0: aa-=z*Q(2,2*skip+a)
        else:
            ll-=2*z
            if a>0:aa-=z*sum((Q(1,i) for i in range(1,a//2)),Q(0))
            else:aa-=z*sum((Q(1,i) for i in range(1,skip+1)),Q(0))
    assert total==0
    return aa,bb,ll
@cache(None)
def exact(n,k,u,a):
    assert a>=-1
    d=(a+1)//2
    aa=bb=ll=Q(0)
    for j in range(d+1):
        p,q,w=base(n-2*j,k,u+j,a%2)
        c=(-1)**j*comb(d,j)
        aa+=c*p;bb+=c*q;ll+=c*w
    return aa,bb,ll
@cache(None)
def integral(n,k,u,a):
    p,q,w=exact(n,k,u,a)
    return arb(p)+arb(q)*arb.pi()**2+arb(w)*arb(2).log()
def add(p,e,c):
    if c!=0:p[e]=p.get(e,0)+c
def op(f,m):
    # Q_y^(1-m/2) L (Q_y^(m/2) f); t=S/x
    p={}
    for (n,k,a),v in f.items():
        def b(i,j,h,c):
            add(p,(i,j,h),v*c);add(p,(i,j+2,h),-v*c)
        b(n,k,a,n*(n+1)-(m+k)*(m+k+1))
        b(n-2,k,a,-n*(n-1)-2*a)
        b(n,k-2,a,k*(k-1))
        # a=0,1. drift L0 t, and radial and angular mixed terms
        assert a in (0,1)
        if a:
            b(n-2,k,-1,2+2*n+2*k)
            b(n-2,k+2,-1,-2-2*n-2*k-2*m)
            b(n-4,k,-1,-2*n);b(n-4,k+2,-1,2*n)
        add(p,(n,k,a),v*Q(m*m,2));add(p,(n,k,a-1),-v*Q(m*m,2))
    return {i:c for i,c in p.items() if c!=0}
def inner(f,g,u,delta=0):
    return sum((c*d*integral(n+r,k+j,u,a+b+delta) for (n,k,a),c in f.items() for (r,j,b),d in g.items()),arb(0))
def odd(l,m,N):
    angular={(1,1):[1],(2,1):[0,1],(3,3):[1],(3,1):[Q(-1,5),0,1]}[l,m]
    p={(l,k,0):Q(c) for k,c in enumerate(angular) if c!=0}
    norm=inner(p,{(-l-2,k,0):c for (_,k,_),c in p.items()},m)
    if l>=2:
        for (_,k,a),c in list(p.items()):
            p[l-2,k,a]=-c*Q(4*l*(l-1)+m*m,4*(4*l-2))
    u=m-1
    r=op(p,m)
    fp=inner(p,r,u)
    # Each correction has finite energy; use finite parts on individual terms.
    basis=[{(-2+l%2-i,(l-m)%2+2*j,a):Q(1)} for i in range(2*N) for j in range(N) for a in (0,1)]
    ops=[op(v,m) for v in basis]
    B=arb_mat([[-inner(v,w,u) for w in ops] for v in basis])
    g=arb_mat([[inner(v,r,u)] for v in basis])
    sol=B.solve(g)
    f={}
    for i,v in enumerate(basis):
        f[next(iter(v))]=sol[i,0].mid()
    h=op(f,m)
    for e,c in r.items():add(h,e,c)
    val=fp+inner(f,r,u)+inner(f,h,u)
    # 1/V = Q_y*2t/(m^2*(1+t)) <= Q_y*(2t-t^2)/m^2
    err=(2*inner(h,h,u,1)-inner(h,h,u,2))/(m*m)
    D=(2*l+1)*norm
    print((l,m),'N',N,'FP',fp.str(14),'D',D.str(12),'K_lo',(val/D).lower().str(35),'K_hi',((val+err)/D).upper().str(35),'width',(err/D).str(6),flush=True)
    return val/D,(val+err)/D
if __name__=='__main__':
    import sys
    ctx.prec=int(sys.argv[1])
    for n in map(int,sys.argv[2:]):
        for i in [(1,1),(2,1),(3,3),(3,1)]:odd(*i,n)
