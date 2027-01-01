"""Equal unit rods, magnetic |m|=1, antisymmetric quadrupole.
All certificates concern the continuous problem. The dense solve ONLY picks a trial polynomial.
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import platform,sys,time,flint
from flint import fmpq_mpoly_ctx,fmpq as Q,fmpq_mat,arb as A,arb_mat,ctx
from math import comb
from functools import lru_cache
ctx.threads=1
R=fmpq_mpoly_ctx.get(['u','v'])
u,v=R.gens()
S=u+v
W=u*v*(1-u*u)*(1-v*v)
def act(N,k):
    # S^(k+2) L (N/S^k)
    out=R.constant(0)
    for x,y in [(u,'u'),(v,'v')]:
        d=N.derivative(y)
        out+=x*(1-x*x)*(S*S*d.derivative(y)-2*k*S*d+k*(k+1)*N)
        out+=(2-6*x*x)*S*(S*d-k*N)-Q(25,4)*x*S*S*N
    return out

def parametrix(dmax):
    T=u-v
    for d in range(3,dmax+1,2):
        def low(p):
            return {k:x for k,x in act(p,5).terms() if sum(k)==d+1}
        base=[u**(d-j)*v**j-v**(d-j)*u**j for j in range((d+1)//2)]
        cols=list(map(low,base))+[low(-T)]
        mat=fmpq_mat([[c.get((i,d+1-i),0) for c in cols] for i in range(d+2)])
        rr,r=mat.rref()
        assert r==len(base) and all(rr[i,i]==1 for i in range(r))
        T+=sum(rr[i,r]*p for i,p in enumerate(base))
        assert not low(T)
    assert all(sum(ij)==dmax+3 for ij,c in act(T,5).terms())
    return T

@lru_cache(None)
def ray(i,k):
    # exact antiderivative at 2 and 1, plus log 2
    a,b=Q(0),0
    for j in range(i+1):
        h=j+1-k
        c=(-1)**(i-j)*comb(i,j)
        if h: a+=c*(Q(2)**h-1)/h
        else: b+=c
    return A(a)+b*A(2).log()
@lru_cache(None)
def moment(i,j,k):
    h=i+j+2-k
    assert h>0
    return (ray(i,k)+ray(j,k))/h
def integ(P,k):
    return sum((A(x)*moment(int(i),int(j),k) for (i,j),x in P.terms()),A(0))
@lru_cache(None)
def weighted(i,j):
    return moment(i+1,j+1,1)-moment(i+3,j+1,1)-moment(i+1,j+3,1)+moment(i+3,j+3,1)

def trial(T,n):
    # residual minimization in L²(W/S) on antisymmetric polynomials
    base=[u**i*v**j-v**i*u**j for i in range(1,n+1) for j in range(min(i,n-i+1))]
    col=[act(p,0)/(S*S) for p in base]
    idx=[[(int(i),int(j),A(c)) for (i,j),c in p.terms()] for p in col]
    rhs=arb_mat([[-integ(p*W*act(T,5),8)] for p in col])
    M=arb_mat(len(base),len(base))
    for i,X in enumerate(idx):
        for j in range(i+1):
            M[i,j]=M[j,i]=sum(a*b*weighted(r+t,s+z) for r,s,a in X for t,z,b in idx[j])
    h=M.mid().solve(rhs.mid(),algorithm='approx').mid()
    return sum(h[i,0].fmpq()*p for i,p in enumerate(base))

def certify(bits,n,d):
    ctx.prec=bits
    ray.cache_clear()
    moment.cache_clear()
    weighted.cache_clear()
    t=time.time()
    print('host',"worker",platform.machine(),'flint',flint.__version__,'bits',bits,'degree',n,'parametrix',d)
    T=parametrix(d)
    H=trial(T,n)
    P=T+S**5*H
    Z=act(P,5)
    assert P.compose(v,u)==-P
    assert min(sum(ij) for ij,c in Z.terms())>=8
    # Everything to here is now exact rational. Bound the exact correction by its energy.
    k0=A(H[(1,0)])
    I=integ(W*P*Z,12)
    B=Q(4,25)*integ(W*Z*Z,15)
    assert B>0
    lo=16*(k0+6*I)
    hi=lo+96*B
    ball=(lo+hi)/2 + A(0,48*B)
    print('trial linear term',k0,'integral',I,'energy <=',B)
    print('lo',lo,'hi',hi,'k2B',ball,'seconds',round(time.time()-t,3))
    assert ball>A('-0.05262935') and ball<A('-0.05262925')
if __name__=='__main__': certify(*map(int,sys.argv[1:]))
