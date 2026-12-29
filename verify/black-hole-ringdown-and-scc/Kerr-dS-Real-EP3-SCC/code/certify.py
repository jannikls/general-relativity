"""Real Krawczyk inclusion and cubic splitting test."""
if not __debug__: raise RuntimeError("no optimization")
from proof import *
def hull(R,x):
    result=R.union(x)
    assert result.contains(x)
    return result
def inclusion(X,func,radius,real):
    assert all(v.is_exact() for v in X)
    box=[hull(v+ball(radius,real),v) for v in X]
    F,A,*_=func(X)
    _,D,*extra=func(box)
    n=len(X)
    inv=A.inv()
    B=Mat([[inv[i,j].mid() for j in range(n)] for i in range(n)])
    if real:assert all(v.imag.is_zero() for v in list(F.entries())+list(D.entries())+list(B.entries()))
    assert B.det().abs_lower()>0
    q=matrix_norm(Mat([[int(i==j) for j in range(n)] for i in range(n)])-B*D)
    e=matrix_norm(B*F)
    print("radius",radius.str(4),"defect",e.str(5),"contraction",q.str(5))
    assert e+q*radius*(1 if real else 2)<radius
    return box,D,extra
def split(box,D,T,f):
    s,L,x,b,L1,L2=box
    assert D[3,1].abs_lower()>0
    k=D[0,1]/D[3,1]
    A=T[0][3]-k*T[1][3]
    B=D[0,3]-k*D[3,3]
    assert A.abs_lower()>0 and B.abs_lower()>0
    print("reduced s^3",A.str(16),"reduced b",B.str(16))
    # unfolding rank after eliminating angular jets
    H=Mat([[D[i,j] for j in (1,4,2,3)] for i in (0,1,3,4)]).det()
    assert H.abs_lower()>0
    print("unfolding minor",H.str(12))
    # uniform angular implicit branch over complex polydisc
    ctx.cap=2
    rho=R('1e-5')
    c=R(2)
    def disk(l):
        return evaluate(S([s+ball(2*rho)]),S([l,1]),S([x]),c,S([b+ball(abs(A/B)*rho**3)]),f,160,real=False)
    dl=R('1e-4')
    G=disk(L)[1]
    F,J=disk(hull(L+ball(dl),L))
    print("angular bound",abs(G[0]).str(5),abs(1-J[1]).str(5),"radial",abs(F[0]).str(5))
    assert abs(G[0])+dl*abs(1-J[1])<dl
    r=R('1e-24')
    rem=F[0].abs_upper()*(r/rho)**4/(1-r/rho)
    assert rem<A.abs_lower()*r**3/4
    print("Rouche scale",r.str(5),"complex b radius",(abs(A/B)*r**3).str(10),"relative remainder",(rem/(A.abs_lower()*r**3)).str(5))
def prove(f):
    print("EP3 f =",f)
    X=refine(f)
    box,D,[T]=inclusion(X,lambda v:jets(v,f,640),R('1e-85'),True)
    s,L,x,b,*_=box
    d,aa,h,M,kp,kc,km=model.geometry(x.real,R(2),f,half)
    assert 0<s.real<1 and 1<s.real*kc/kp<2
    assert L.real<1 and aa*(s.real*kc)**2<1
    print("horizons -d,x,1,c",(-d).str(14),x.real.str(14),1,2)
    print("kappa*M inner,event,cosmological",*((M*v).str(16) for v in (km,kp,kc)))
    print("box",*(v.str(90) for v in box))
    print("a/M Q/M Lambda*M^2 mu*M omega*M beta_mode")
    print(*(v.str(23) for v in physical(x.real,R(2),b.real,f,s)))
    split(box,D,T,f)
    return box
if __name__=='__main__':
    left,right=prove(R(1)),prove(half)
    assert all(not a.overlaps(b) for a,b in zip(left,right))
