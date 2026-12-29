"""Fixed-spin and exceptional point checks adapted from M6."""
from core import *
acb,arb,acb_series,acb_mat=C,R,S,flint.acb_mat
def fraction(D,N,j,ang=False,R=0):
    """Finite rational approximant, right terminal ratio R=u[N+1]/u[N]."""
    L=0
    for i in range(j):
        a,b,c=abc(D,i,ang)
        L=-a/(b+c*L)
    for i in range(N,j,-1):
        a,b,c=abc(D,i,ang)
        R=-c/(b+a*R)
    a,b,c=abc(D,j,ang)
    return b+a*R+c*L

def jets(s,l,m,X,N=1500,j=0,K=100,order=2,terminal=0):
    """Residual, gradient and Hessian via polarized directional Taylor jets. X=(w,A,a)."""
    assert s in (0,-1,-2) and l>=max(abs(s),abs(m)) and 0<=j<N and K>l
    ctx.cap=order+1
    F,G={},{}
    for d in [(0,),(1,),(2,)]+([(0,1),(0,2),(1,2)] if order>=2 else []):
        Y=[acb_series([x,int(i in d)]) for i,x in enumerate(X)]
        for T,D,n,h,ang in [(F,radial(*Y),N,j,False),
                             (G,angular(*Y),K,l-max(abs(s),abs(m)),True)]:
            v=fraction(D,n,h,ang,0 if ang else terminal)
            if len(d)==1:
                i=d[0]
                T[()]=v[0]
                T[i]=v[1]
                if order>=2:T[i,i]=2*v[2]
                if order>=3:T[i,i,i]=6*v[3]
            else:
                i,k=d
                T[i,k]=T[k,i]=v[2]-(T[i,i]+T[k,k])/2
    return F,G

def system(F,G,ep=True):
    eq=[F[()],G[()]]
    J=[[T[i] for i in range(3 if ep else 2)] for T in (F,G)]
    if ep:
        eq.append(F[0]*G[1]-G[0]*F[1])
        J.append([F[0,i]*G[1]+F[0]*G[1,i]-G[0,i]*F[1]-G[0]*F[1,i] for i in range(3)])
    return acb_mat([[v] for v in eq]),acb_mat(J)

def refine(mode,X,N=1500,j=0,K=100,ep=True,steps=8):
    X=list(map(acb,X))
    for _ in range(steps):
        V,J=system(*jets(*mode,X,N,j,K,2 if ep else 1),ep)
        D=J.solve(V)
        assert all(D[i,0].is_finite() for i in range(D.nrows()))
        for i in range(D.nrows()): X[i]=(X[i]-D[i,0]).mid()
        if max(abs(D[i,0]) for i in range(D.nrows())) < arb("1e-70"):break
    return X

def envelope(D,N,j,ang=False,start=None):
    """Enclose all intermediate ratios by disks, and propagate truncation error."""
    if start is None:
        assert ang
        x,y,z,v,r,t=D
        L=2*(1+abs(r))
        assert abs(z)+abs(v)/N+2*(2+arb(12)/N+arb(10)/N**2)*L<N
        start=acb(0),L/N
    m,e=start
    e=(m.rad()+e).upper()
    m=m.mid()
    radius=e
    for i in range(N,j,-1):
        a,b,g=abc(D,i,ang)
        d=b+a*m
        lo=d.abs_lower()-abs(acb(a)).upper()*radius
        assert lo>0,(i,lo)
        y=-g/d
        lip=(abs(acb(a)).upper()*y.abs_upper()/lo).upper()
        radius=(y.rad()+lip*radius).upper()
        m=y.mid()
        # Neither the exact tail nor the finite approximant has to be
        # centered at m. Both denominators must use the disk lower bound.
        e=(abs(acb(a)).upper()*g.abs_upper()*e/(lo*lo)).upper()
    L=0
    for i in range(j):
        a,b,g=abc(D,i,ang)
        L=-a/(b+g*L)
        assert L.is_finite()
    a,b,g=abc(D,j,ang)
    M=(abs(b+a*m+g*L)+abs(a)*radius).upper()
    assert M.is_finite()
    return start[0].mid(),M,(abs(a)*e).upper()

def outer(mode,X,N,j,K,rho):
    s,l,m=mode
    Z=[x+box(rho) for x in X]
    assert (1-Z[2]*Z[2]).real>0 and (Z[0]*(1-Z[2]*Z[2]).sqrt()).real>0
    D=radial(*Z)
    assert not D[1].imag.contains(0) # event exponent nonresonant
    return envelope(D,N,j,start=tail(D,N,cd=cfdata(*Z))),envelope(angular(*Z),K,l-max(abs(s),abs(m)),True)

def widen(T,M,e,h,rho):
    # For |multi-index| k<=2, bound changes via 3rd derivatives on half polydisk
    assert h<rho/2
    return {i:v+box((2*e/rho**k+3*h*6*M*(2/rho)**(k+1)).upper())
            for i,v in T.items() for k in [len(i) if isinstance(i,tuple) else 1]}

def norm(Z):
    return max(sum(Z[i,j].abs_upper() for j in range(Z.ncols())).upper() for i in range(Z.nrows()))

def check(Ts,bounds,h,rho,ep=True):
    def enlarged(r):return [widen(T,M,e,r,rho) for T,(_,M,e) in zip(Ts,bounds)]
    V,J=system(*enlarged(0),ep)
    F,G=enlarged(h)
    _,U=system(F,G,ep)
    C=J.inv()
    I=acb_mat([[int(i==j) for j in range(J.nrows())] for i in range(J.nrows())])
    q=norm(I-C*U)
    d=norm(C*V)
    assert q<1 and d+q*h<h,(q,d,h)
    assert G[1].abs_lower()>0
    return F,G,q,d

def reduced(F,G):
    u=-G[0]/G[1]
    lam=F[1]/G[1]
    B=F[2]-lam*G[2]
    C=sum((F[i,j]-lam*G[i,j])*v*w for i,v in enumerate([1,u]) for j,w in enumerate([1,u]))/2
    assert B.abs_lower()>0 and C.abs_lower()>0
    return u,lam,B,C

def prove(mode,X,N,j,K=120,ep=True,h='1e-40',rho='1e-7',verbose=True):
    h,rho=arb(h),arb(rho)
    bounds=outer(mode,X,N,j,K,rho)
    Ts=jets(*mode,X,N,j,K,2 if ep else 1,bounds[0][0])
    F,G,q,d=check(Ts,bounds,h,rho,ep)
    if ep:reduced(F,G)
    return F,G,bounds,q,d

mode=(-2,2,2)
def point(w,A,a,j):
    N=9300 if a.real>R(".93") and j==5 else 5600
    X=refine(mode,[w,A,a],720,j,ep=False,steps=5)
    X=refine(mode,X,N,j,ep=False,steps=2)
    F,G,*_=prove(mode,X,N,j,ep=False,h='1e-42',rho='1e-7')
    return X[0]+box(R('1e-42')),X[1]+box(R('1e-42')),-G[0]/G[1]
def ep():
    row=(ROOT/'ep.csv').read_text().strip().split(',')
    X=[C(*row[i:i+2]) for i in [6,8,10]]
    F,G,*_=prove(mode,X,11000,4,h='1e-48',rho='1e-9')
    _,_,B,D=reduced(F,G)
    # Bound the true EP, including the contraction radius.
    star=X[2]+box(R('1e-48'))
    assert R('.89693') < R('.89766735') < star.real < R('.89766736') < R('.89894')
    assert R('.00863063') < star.imag < R('.00863064')
    print("EP",X[2].str(19),X[0].str(19),"splitting",(-B/D).sqrt().str(14))
    return X
