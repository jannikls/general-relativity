if not __debug__:
    raise SystemExit("Unoptimized Python required")
from itertools import product
from functools import lru_cache
import sympy as S
from sympy import I, diff, cancel, Matrix, diag, symbols, expand
r,x,a,w,m,b,L,v = symbols('r x a w m b L v')
D=r*r-2*r+a*a
Z=r*r+a*a*x*x
s2=1-x*x
K=(r*r+a*a)*w-a*m
idx=range(4)
def ck(expr,tag):
    for e in expr if isinstance(expr,(S.MatrixBase,list,tuple)) else [expr]:
        if e!=0 and S.cancel(S.together(e))!=0:
            raise ValueError((tag,S.factor(e)))
def metric(a):
    d=D.subs(globals()['a'],a)
    z=r*r+a*a*x*x
    g=diag(-1+2*r/z,z/d,z/s2,s2*(r*r+a*a+2*r*a*a*s2/z))
    g[0,3]=g[3,0]=-2*r*a*s2/z
    return g
def geometry():
    g=metric(a)
    ck(g.det()+Z**2,'det')
    inv=g.inv().applyfunc(cancel)
    ck(g*inv-S.eye(4),'inverse')
    p2=2*r*(r*r+a*a)
    ck(inv[0,0]+inv[1,1]*p2/D**2+1,'unit lapse')
    l=Matrix([(r*r+a*a)/D,1,0,a/D])
    n=Matrix([r*r+a*a,-D,0,a])/(2*Z)
    # m multiplied by sqrt(2)*sin(theta)*(r+iax)
    u=Matrix([I*a*s2,0,-s2,I])
    t=Matrix.hstack(l,n,u,u.subs(I,-I))
    ck(t.T*g*t-Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,0,2*s2*Z],[0,0,2*s2*Z,0]]),'Kinnersley')
    print("BL metric, inverse, determinant, Kinnersley tetrad, geodesic lapse OK",flush=True)

def monopole():
    g=metric(0)
    inv=g.inv()
    def der(i,y):
        return diff(y,r) if i==1 else diff(y,x) if i==2 else S.S.Zero
    @lru_cache(None)
    def G(i,j,k):
        return cancel(sum(inv[i,l]*(der(j,g[l,k])+der(k,g[j,l])-der(l,g[j,k]))/2 for l in idx))
    @lru_cache(None)
    def R(i,j,k,l):
        return cancel(der(k,G(i,l,j))-der(l,G(i,k,j))+sum(G(i,k,t)*G(t,l,j)-G(i,l,t)*G(t,k,j) for t in idx))
    ck([sum(R(i,j,i,l) for i in idx) for j,l in product(idx,repeat=2)],'Ricci')
    # diagonal curvature operator in mixed components
    A=Matrix(4,4,lambda i,j: cancel(r**3*R(i,j,i,j)*inv[j,j]))
    ck(A-Matrix([[0,2,-1,-1],[2,0,-1,-1],[-1,-1,0,2],[-1,-1,2,0]]),'curvature')
    f=1-2/r
    c,y,z=symbols('gamma y z')
    B=2+b*r**3
    U=2/r**3+b+(24*(1-r)*b+6*r**3*(r-4)*b*b)/B**2
    zz=((c*c+f*U)*y-f*diff(f,r)*z)/f**2
    def dr(e):
        return S.factor(S.together(diff(e,r)+diff(e,y)*z+diff(e,z)*zz))
    J=2*(((1-r)/(f*r**3)+3*b*r/B)*y+z/r)
    H1=-c*J
    C=2*((f/r**3-b*(6*r+r**3*b-10)/(2*r*B))*y-f*z/r**2)
    ck(Matrix([J/2,C/2]).jacobian([y,z]).det()-B/(2*r**5),'invertibility')
    H0=S.factor(-f*dr(J)-2*(r-1)/r**2*J)
    H2=S.factor(H0-2*C)
    # h_{ll} = (H0+2H1+H2)/f
    h=diag(f*H0,H2/f,r*r*C/s2,r*r*s2*C)
    h[0,1]=h[1,0]=H1
    ck((inv*h).trace(),'trace')
    @lru_cache(None)
    def grad(k,i,j):
        return S.factor(S.together((c*h[i,j] if k==0 else dr(h[i,j]) if k==1 else der(k,h[i,j]))-
                      sum(G(l,k,i)*h[l,j]+G(l,k,j)*h[i,l] for l in idx)))
    ck([sum(inv[k,k]*grad(k,k,j) for k in idx) for j in idx],'div')
    for i in idx:
        for j in range(i,4):
            E=-b*h[i,j]
            for k in idx:
                H=grad(k,i,j)
                E+=inv[k,k]*((c*H if k==0 else dr(H) if k==1 else der(k,H))-
                    sum(G(l,k,k)*grad(l,i,j)+G(l,k,i)*grad(k,l,j)+G(l,k,j)*grad(k,i,l) for l in idx))
                E+=2*g[i,i]*sum(R(i,k,j,l)*inv[k,k]*inv[l,l]*h[k,l] for l in idx)
            ck(E,('FP',i,j))
    # Verify an injective static map at horizon and regularity in ingoing coordinates.
    for e in [h[0,0],H1-H0,(H0-2*H1+H2)/f,C]:
        den=S.factor(e.subs(z,z+c*y/f)).as_numer_denom()[1]
        if den.subs(r,2)==0:
            res=S.factor((r-2)*e.subs(z,z+c*y/f)).subs(r,2)
            ck(res.subs(z,U.subs(r,2)*y/(S.Rational(1,2)+2*c)),'ingoing residue')
    print("Schwarzschild BCP reconstruction: Ricci, curvature, trace, 4 divergences, 10 FP and horizon OK",flush=True)
    hh=S.factor((H0+2*H1+H2)/f)
    d=r*r-2*r
    k=I*c*r*r
    op=d*dr(dr(hh))+3*diff(d,r)*dr(hh)+((k*k-2*I*k*diff(d,r))/d-8*c*r-b*r*r+6)*hh
    A=b*b*r**4-8*b*c*r**3+(-4*b+8*c*c)*r**2+8*b*r-4*c
    ck(A*op-d*diff(A,r)*dr(hh)+(d*diff(A,r,2)-(2*diff(d,r)+I*k)*diff(A,r))*hh,'L2 monopole')
    print('BCP -> Dias-Santos physical radial equation OK',flush=True)

def radial():
    q=2*b*L-4*b*r+8*I*w
    A=b*b*r**4
    def adj(A):
        return expand(D*diff(A,r,3)-(diff(D,r)+2*I*K)*diff(A,r,2)+
                (v+2+2*a*m*w-a*a*w*w+6*I*w*r-b*r*r)*diff(A,r)-q*A)
    for n in range(4,0,-1):
        A=expand(A-r**(n-1)*adj(A).coeff(r,n)/(b*(5-n)))
    F=adj(A)
    if r in F.free_symbols:
        raise ValueError('degree')
    ck(F.coeff(L,5)+4*b**3/3,'quintic')
    ax=L**2*b**2+5*I*L*b*w-b*v-2*b-4*w*w
    po=L**3*b**2+5*I*L**2*b*w-4*L*b*v-2*L*b-4*L*w*w-12*I*v*w
    ck(F.subs(a,0)+4*ax*po/(3*b),'Schwarzschild parity factors')
    f=S.Function('f')(r)
    T=D*diff(f,r,2)+3*diff(D,r)*diff(f,r)+((K*K-2*I*K*diff(D,r))/D+
                8*I*w*r-b*r*r+6+2*a*m*w-a*a*w*w+v)*f
    # The product rule leaves only derivatives of A after subtracting A L3.
    extra=-D*diff(A,r)*diff(f,r)+(D*diff(A,r,2)-(2*diff(D,r)+I*K)*diff(A,r))*f
    ck(diff(A,r)*T+diff(extra,r)-I*K/D*extra-A*q*f-F*f,'physical integral')
    print("Quartic, D L2 - A L3 = F, Schwarzschild axial and polar factors OK",flush=True)
    return F

def angular(F):
    t=symbols('t')
    sn=2*t/(1+t*t)
    cs=(1-t*t)/(1+t*t)
    cot=cs/sn
    Q=m/sn-a*w*sn
    B=S.zeros(5)
    C=S.diag(*[-I*(a*s*cs+s*s*w/b) for s in range(2,-3,-1)])
    V=S.diag(*[-(m+s*cs)**2/sn**2+a*a*(w*w-b)*cs**2-2*s*a*w*cs-s*s for s in range(2,-3,-1)])
    for i,j,z,n,k in [(0,1,1,-1,-2*b),(1,0,1/b,2,2),(1,2,-S.Rational(3,2),0,3*b),(2,1,-1/b,1,-2)]:
        for h in (1,-1):
            u,p=(i,j) if h==1 else (4-i,4-j)
            B[u,p]=z
            C[u,p]=z*((1 if u>p else -1)*Q+n*cot)
            V[u,p]=I*a*sn*k*h
    # For m=0, plain weight reversal sends a to -a. Conjugation
    # at imaginary frequency does the same. Reflection uses signed reversal.
    rev=S.eye(5)[::-1,:]
    signed=S.diag(1,-1,1,-1,1)*rev
    for op,sign in [(B,-1),(C,1),(V,1)]:
        ck(signed*op.subs(t,1/t)*signed-sign*op,'parity')
        J=op.subs(m,0)
        ck(rev*J*rev-J.subs(a,-a),'axisymmetric spin reversal')
        ck(J.xreplace({I:-I,w:-w}).expand()-J.subs(a,-a),'reality')
    print("Joint angular reflection, axisymmetric evenness and reality OK")
    def dt(y):
        return y.diff(t)*(1+t*t)/2
    ck(B*dt(cot)+B*V-V*B-2*dt(C),'commutator 1')
    ck(B*dt(V)+C*V-V*C-dt(dt(C))-cot*dt(C),'commutator 0')
    H=C.row_join(B).col_join((dt(C)-B*V+v*B).row_join(C-cot*B)).subs(t,1)
    # Clear all inverse masses before Horner evaluation over the polynomial ring.
    from sympy.polys.matrices import DomainMatrix
    poly=S.Poly(expand(b**6*F.subs(L,L/b)),L)
    dom=S.QQ_I.poly_ring(a,m,w,b,v)
    X=DomainMatrix.from_Matrix((b*H).applyfunc(cancel)).convert_to(dom)
    E=DomainMatrix.eye(10,dom)
    T=E*dom.from_sympy(poly.LC())
    for k in range(4,-1,-1):
        T=T*X+E*dom.from_sympy(poly.nth(k))
    if not T.is_zero_matrix:
        raise ValueError('spectral curve')
    print("K1,K2 commutator and F on all equatorial Cauchy data OK",flush=True)

def kerr_curvature():
    # Compute R_{ijkl} directly. Compare to its six-by-six principal frame form.
    g=metric(a)
    ig=g.inv().applyfunc(S.factor)
    @lru_cache(None)
    def dg(i,j,k):
        return S.factor(diff(g[i,j],r if k==1 else x)) if k in [1,2] else S.S.Zero
    @lru_cache(None)
    def G(i,j,k):
        return S.factor((dg(i,j,k)+dg(i,k,j)-dg(j,k,i))/2)
    @lru_cache(None)
    def dd(i,j,k,l):
        return diff(dg(i,j,k),r if l==1 else x) if l in [1,2] else S.S.Zero
    def ri(i,j,k,l):
        return (dd(i,l,j,k)+dd(j,k,i,l)-dd(i,k,j,l)-dd(j,l,i,k))/2+sum(
            ig[p,q]*(G(p,i,l)*G(q,j,k)-G(p,i,k)*G(q,j,l)) for p,q in product(idx,repeat=2) if ig[p,q]!=0)
    co=diag(S.sqrt(D/Z),S.sqrt(Z/D),-S.sqrt(Z/s2),S.sqrt(s2/Z))
    co[0,3]=-a*s2*co[0,0]
    co[3,0]=-a*co[3,3]
    co[3,3]*=r*r+a*a
    pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
    # use positive square roots in exterior
    def minor(i,j,k,l):
        return S.powdenest(S.factor(co[i,k]*co[j,l]-co[i,l]*co[j,k]),force=True)
    W=Matrix([[minor(i,j,k,l) for k,l in pairs] for i,j in pairs])
    E=r*(r*r-3*a*a*x*x)/Z**3
    H=-a*x*(3*r*r-a*a*x*x)/Z**3
    P=diag(-2,1,1)
    rot=Matrix([[E*P,H*P],[H*P,-E*P]])
    # x=cos(theta) reverses coordinate orientation
    for u,(i,j) in enumerate(pairs):
        for v1,(k,l) in enumerate(pairs[:u+1]):
            e=(W[:,u].T*rot*W[:,v1])[0]
            e=S.factor(e).subs({S.sqrt(D/Z)*S.sqrt(Z/D):1,S.sqrt(s2/Z)*S.sqrt(Z/s2):1})
            e=S.refine(S.powdenest(e,force=True))
            ck(ri(i,j,k,l)-e,('Riemann',u,v1))
    print("All 21 independent BL Kerr Riemann matrix entries OK",flush=True)

def current():
    # In a spacetime normal frame and a bundle frame parallel at the point.
    # Check each ordered fibre pair by contraction with symmetric 2x2 matrices.
    def symmat(tag):
        i,j,k=symbols(tag+'0:3')
        return Matrix([[i,j],[j,k]])
    h=Matrix(symbols('h0:2'))
    U=[Matrix(symbols('u%d_0:2'%i)) for i in idx]
    V=[[Matrix(symbols('v%d%d_0:2'%(i,j))) for j in idx] for i in idx]
    G=symmat('g')
    H=[symmat('hg%d_'%i) for i in idx]
    f=[-1,1,1,1]
    dN=Matrix(4,4,lambda i,j:S.Symbol('N%d%d'%(i,j)))
    dot=lambda x,y,B=G:(x.T*B*y)[0]
    q=b+S.Symbol("shift")
    def prod(i,u,v,du,dv):
        return dot(du,v)+dot(u,dv)+dot(u,v,H[i])
    tr=sum(f[j]*dot(U[j],U[j]) for j in idx)+q*dot(h,h)
    T=Matrix(4,4,lambda i,j:dot(U[i],U[j])-(f[i]*tr/2 if i==j else 0))
    def grad(i):
        z=prod(i,U[i],U[0],V[i][i],V[i][0])
        if i==0:
            z+=(sum(f[j]*prod(0,U[j],U[j],V[0][j],V[0][j]) for j in idx)+q*prod(0,h,h,U[0],U[0]))/2
        return z
    # minus divergence of J^a=-T^a_b N^b, N=e0
    lhs=sum(f[i]*(grad(i)+sum(T[i,j]*dN[i,j] for j in idx)) for i in idx)
    rhs=dot(sum((f[i]*V[i][i] for i in idx),S.zeros(2,1))-q*h,U[0])+sum(
        f[i]*(dot(U[i],V[i][0]-V[0][i])+dot(U[i],U[0],H[i])-dot(U[i],U[i],H[0])/2+
              sum(T[i,j]*dN[i,j] for j in idx)) for i in idx)-q*dot(h,h,H[0])/2
    ck(expand(lhs-rhs),'energy current')
    ck(T[0,0]-(sum(dot(u,u) for u in U)+q*dot(h,h))/2,'density')
    # Bivector action of a boost transverse to the principal plane
    u,t=symbols('u t')
    boost=Matrix([[t,0,0,u],[0,1,0,0],[0,0,1,0],[u,0,0,t]])
    pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
    W=Matrix([[boost[i,k]*boost[j,l]-boost[i,l]*boost[j,k] for k,l in pairs] for i,j in pairs])
    E,H=symbols('E H')
    P=diag(-2,1,1)
    R=W.T*Matrix([[E*P,H*P],[H*P,-E*P]])*W
    ck(S.rem(4*sum(z*z for z in R),t*t-1-u*u,t)-48*(E*E+H*H)*(1+6*u*u+6*u**4),'boost')
    ck(S.rem(4*sum(z*z for z in R[:,:3])-2*sum(z*z for z in R),t*t-1-u*u,t),'temporal bivectors')
    ck(S.rem(4*sum(z*z for z in R),t*t-1-u*u,t)-S.rem(8*sum(z*z for z in R[:,:3]),t*t-1-u*u,t),'commutator subset')
    print("Energy current product rule, positive density and boosted curvature norm OK")

def hardy():
    z,y,dy=symbols('z y dy')
    P=(1-z)*(1-3*z)
    ck(diff(z*diff(P,z),z)+4*P/(1-z),'Hardy polynomial')
    flux=z*diff(P,z)*y*y/P
    ck(z*dy**2-4*y*y/(1-z)-z*(dy-y*diff(P,z)/P)**2-diff(flux,z)-dy*diff(flux,y),'Hardy square')
    for point,power in [(0,0),(S.Rational(1,3),1),(1,1)]:
        ck(S.limit(flux.subs(y,(z-point)**power),z,point),'boundary')
    ck((r*(r-2)*diff(1-2/r,r)).subs(r,2/(1-z))-2*z,'kinetic')
    ck(8/(2/(1-z))*diff(2/(1-z),z)-8/(1-z),'Hardy potential')
    T=Matrix([[0,2,-1,-1],[2,0,-1,-1],[-1,-1,0,2],[-1,-1,2,0]])
    W=Matrix([[1,1,1,0],[1,1,-1,0],[-1,1,0,1],[-1,1,0,-1]])
    ck(T*W-W*diag(4,0,-2,-2),'Hardy spectrum')
    ck(W.T*W-diag(4,4,2,2),'norm')
    print('Euclidean negative direction and Hardy identity with three boundary limits OK')

def lapse():
    A=(r*r+a*a)**2-a*a*D*s2
    alpha2=D*Z/A
    om=2*a*r/A
    g=metric(a)
    ck(g[3,3]-A*s2/Z,'azimuth')
    ck(g[0,3]+om*g[3,3],'shift')
    ck(g[0,0]+alpha2-om**2*g[3,3],'lapse')
    # Projected Lie derivative and acceleration from Christoffels
    inv=g.inv().applyfunc(cancel)
    def der(k,z):return diff(z,r) if k==1 else diff(z,x) if k==2 else S.S.Zero
    def conn(i,j):
        return sum(inv[0,k]*(der(i,g[j,k])+der(j,g[i,k])-der(k,g[i,j]))/2 for k in idx)
    for i in range(1,4):
        ck(alpha2*(conn(0,i)+om*conn(3,i))-der(i,alpha2)/2,'acceleration')
        for j in range(1,4):
            ck(2*alpha2*conn(i,j)-g[3,j]*der(i,om)-g[3,i]*der(j,om),'strain')
    u=1/r
    z=a*a*u*u
    S0=1+z*x*x
    d=D*u*u
    A0=A*u**4
    T=2*(1+z)-z*(1-u)*s2
    def grad(y):return (D*diff(y,r)**2+s2*diff(y,x)**2)/Z
    ck(grad(alpha2)/(4*alpha2)-u*u/A0*((1-u+d*(1/S0-T/A0))**2+d*z*z*x*x*s2*(1/S0-d/A0)**2),'L2')
    ck(g[3,3]*grad(om)/4-u**4*z*s2/(S0**2*A0)*(d*(1-2*T/A0)**2+4*z*z*d*d*x*x*s2/A0**2),'Z2')
    ck((a*a*s2/Z)*(alpha2)-z*d*s2/A0,'boost square')
    ck(1-u+d*(1/S0-T/A0)-u*((1+z)**2*(1-x*x*z)-4*u*z*s2)/(S0*A0),'factored radial')
    ck(A0-2*T+3+z+x*x*z*(1-z),'factored shear')
    ck(A0-d*S0-2*u*(1+z),'factored angular')
    print('BL normal, raw acceleration, two shear components and transverse boost OK',flush=True)
