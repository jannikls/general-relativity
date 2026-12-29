"""Constrained symbol via polarization of the raw torsion quadratic.
Use the variation of an arbitrary frame torsion to retain the lower terms."""
import sympy as s
from raw import scalar,product,I,eta
from itertools import combinations_with_replacement
S=s.symbols
G=s.diag(*eta)
eye=s.eye(4)
w,k,l,P,Q,p,H,g,q,r,c,J,z,X,kap,mu=S('w k l P Q p H g q r c J z X kap mu')
xi=s.Matrix([w,k,l,0]);grad=s.Matrix([P,Q,0,0])
a,b,h,U,V,W=S('a b h U V W')
idx=list(product(I,repeat=3))
def unit(i,j):return eye[:,i]*eye[j,:]
def boost(i):return unit(0,i)+unit(i,0)
def rot(i):return s.Matrix(4,4,lambda j,k:s.LeviCivita(i,k,j) if j*k else 0)
generators=[boost(1),boost(2),rot(3),boost(3),rot(2),rot(1)]
def wedge(v,M):
    return {(i,j,k):v[j]*M[i,k]-v[k]*M[i,j] for i,j,k in idx}
def add(*tensors):return {u:sum(t[u] for t in tensors) for u in idx}
def pair(A,B):
    # Extract the cross coefficient directly.
    t=s.Dummy()
    return s.expand(scalar({i:A[i]+t*B[i] for i in idx})).coeff(t)
def check(expr):
    if isinstance(expr,s.MatrixBase):return [check(x) for x in expr]
    assert s.cancel(expr)==0,s.factor(expr)
def torsion():
    L,Z,Y=S('L Z Y')
    R=rot(1)
    C=add(wedge(eye[:,1],p*unit(0,0)+H*unit(1,0)),
          wedge(eye[:,0],g*(unit(2,2)+unit(3,3))+Y*R),
          wedge(eye[:,1],q*(unit(2,2)+unit(3,3))+Z*R),
          wedge(eye[:,2],2*L*unit(1,3)))
    check(scalar(C)-(-4*H*g-4*p*q+2*g*g-2*q*q+2*L*L-4*L*Z))
    rows=s.Matrix(4,4,lambda i,j:pair(C,wedge(grad,G*unit(i,j))))
    d=2*(g-H)*P-2*(p+q)*Q
    check(rows-s.Matrix([[4*q*Q,-4*q*P,0,0],[-4*g*Q,4*g*P,0,0],[0,0,d,2*L*Q],[0,0,-2*L*Q,d]]))
    print('General rotated scalar, 16 Z coefficients and skew projections OK')
    return {i:x.subs({L:0,Y:0,Z:0}) for i,x in C.items()}
def extra(C):
    def row(A,B,v=xi):return pair(wedge(grad,A),wedge(v,B))/2
    K=s.Matrix([[row(A,B) for B in generators] for A in generators])
    check(K+K.T);check(K[3:,:3]);check(K[3:,3:].det())
    Z=s.Matrix([pair(C,wedge(xi,A)) for A in generators])
    check(Z[3:,:])
    # PG switch, and a radial control
    front={p:0,H:g/2,q:0,l:0}
    check(Z.subs(front).subs({w:1,k:0}))
    check(Z.subs(front).subs({w:0,k:1})[0]+4*g)
    print('Lorentz W/e =',list(Z),'flat switch loss and radial control OK')
    M=K[:3,:3].row_join(Z[:3,:]/2).col_join(Z[:3,:].T.row_join(s.zeros(1)))
    A=P*k-Q*w
    F=2*r*kap+c*c
    E=r*(kap-3*X)/2
    O=r*((1+6*mu)*kap+3*X)/2
    Lc=c*w+J*k
    # Compare determinants modulo the two background identities. Use
    # Groebner reduction without ever localizing at a nonzero J.
    rel=s.groebner([J**2-F,r*(J*H-c*p)+3*X+kap],H,p,J,c,r,X,kap,w,k,l,z,domain=s.QQ)
    den=M.det().subs({g:-J/r**2,q:c/r**2,P:z*J,Q:-z*c})
    residue=s.cancel(r**4*den+8*z**2*(Lc**2+E*l**2)**2)
    assert rel.reduce(s.expand(residue))[1]==0
    print('Even determinant = -8 z^2/r^4 (S^2+E l^2)^2, including J=0')
    Lmat=U*boost(3)+V*rot(2)+W*rot(1)
    hmat=sum((x*(unit(i,3)+unit(3,i)) for i,x in enumerate((a,b,h))),s.zeros(4))
    B=G*hmat/2
    odd=generators[3:]
    vertical=lambda M:s.Matrix([row(A,M) for A in odd])
    check(vertical(Lmat)-s.Matrix([-A*V+P*l*W,A*U+Q*l*W,-l*(P*U+Q*V)]))
    check(2*vertical(B)-s.Matrix([-A*b-P*l*h,-A*a-Q*l*h,l*(P*a-Q*b)]))
    # Algebraic coefficients from varying all three frame indices,
    # including the motion of the Cartesian axes at a sphere origin.
    def lower(M):
        alg={(i,j,k):sum(M[i,o]*C[o,j,k]-M[o,j]*C[i,o,k]-M[o,k]*C[i,j,o] for o in I)
             for i,j,k in idx}
        dC=add(alg,*(wedge(eye[:,j],(R*M-M*R)/r) for j,R in [(2,rot(3)),(3,-rot(2))]))
        def test(A):
            return s.factor((pair(dC,wedge(grad,A))+pair(C,wedge(-M.T*grad,A)))/2)
        return s.Matrix([test(A) for A in odd]),test(B)
    lv,mt=lower(Lmat)
    lh,_=lower(B)
    check(lv.subs({q:c/r**2,g:-J/r**2,P:z*J,Q:-z*c})-
          s.Matrix([Q*U-P*V,P*U-Q*V,-2*Q*W]).subs({P:z*J,Q:-z*c})/r)
    check(lh[2]);check(s.diff(mt,h))
    # Terms left in the two transport rows after shifting U,V.
    rem=lh+s.Matrix([Q*a+P*b,P*a+Q*b,0])/(2*r)
    check((rem-s.Matrix([(Q*a-P*b)/r,0,0])).subs({P:z*J,Q:-z*c,g:-J/r**2,q:c/r**2}))
    print('Exact B_h=(Qa-Pb)/r, C_h=0')
    print('Moving axes, full algebraic odd metric columns',list(lh))
    source=pair(wedge(grad,B),wedge(xi,Lmat))
    check(source-(a*(A*V-P*l*W)+b*(A*U+Q*l*W)+h*l*(P*U+Q*V)))
    check(source+2*(s.Matrix([U,V,W]).dot(vertical(B))))
    print('Odd source',s.collect(source,[a,b,h]))
    # Uneliminated two transport rows with all angular orders. Retain
    # algebraic metric terms; they must not contain sphere derivatives.
    u,v,y,N,du,dv,DP,DQ,Dz,B1,B2,T=S('u v y N du dv DP DQ Dz B1 B2 T')
    trans=[-dv+P*N*W/r+(Q*u-P*v)/r+P*T+B1,
           du+Q*N*W/r+(P*u-Q*v)/r+Q*T+B2]
    rates=s.solve(trans,[du,dv])
    dchi=(P*rates[du]+Q*rates[dv]+DP*u+DQ*v).subs(v,(y/N-P*u)/Q)
    assert not dchi.expand().has(T,W)
    drift=dchi.expand().coeff(u)
    Fr=2*kap-6*X+6*mu*c*c/r
    follow={P:z*J,Q:-z*c,DP:Dz*J+z*z*Fr/2,DQ:-Dz*c-z*z*3*mu*c*J/r}
    check(s.cancel(drift.subs(follow)).expand().subs(J**2,F)+2*z**2*O/r)
    print('D chi coefficient',drift,' -> -2 z^2 O/r')
    check(rates[du].subs(W,y/(2*Q)).expand().coeff(N)+y/(2*r))
    assert s.simplify(drift.subs({DP:0,DQ:0})-drift)!=0
    check((P*rates[du]+Q*rates[dv]).expand().coeff(T))
    # Real derivative convention N^2 = -r^2 l^2
    principal=s.Matrix([[0,-1/(2*r)],[-2*z**2*O/r,0]])
    check((z*Lc*s.eye(2)-N*principal).det().expand().subs(N**2,-r**2*l**2)-z*z*(Lc**2+O*l*l))
    delta,ga=S('delta gamma')
    evec=s.Matrix([1,-2*r*delta*ga])
    check(((principal-delta*ga*s.eye(2))*evec).applyfunc(lambda x:x.expand().subs(ga**2,z**2*O/(delta*r)**2)))
    print('Odd raw det zero; rescaled quadratic S^2+O l^2, growing eigenvector OK')
    # At zero metric displacement constant internal motions simply
    # conjugate the background equation. Only derivatives survive.
    cart=add(*(wedge(eye[:,j],(R*Lmat-Lmat*R)/r) for j,R in [(2,rot(3)),(3,-rot(2))]))
    axis=pair(wedge(grad,B),cart)
    term=axis+a*(Q*U-P*V)/r-b*(P*U-Q*V)/r
    check(term-2*U*(Q*a-P*b)/r)
    n0,n1,phi,vel=S('n0 n1 phi vel')
    normal=term.subs({a:n0,b:n1})
    delta=P*n1-Q*n0
    check(normal+2*delta*U/r)
    constraint=phi*(N-2/N)*vel/r-normal
    kstar=s.solve(constraint,vel)[0]
    check(kstar+2*delta*U/(phi*(N-2/N)))
    print('Initial odd constraint k_* =',kstar)
    assert s.simplify(constraint.subs(vel,-kstar))!=0
    # Sphere curvature terms checked on a real zonal harmonic in polar
    # coordinates. T_theta,phi= (X_phi,theta-2cot theta X_phi)/N.
    for n in (2,3,7,18):
        x=s.Symbol('x')
        M=n*(n+1)
        f=s.legendre(n,x)
        Xphi=-(1-x*x)*f.diff(x) # normalization omitted on both sides
        t=-(1-x*x)*Xphi.diff(x)-2*x*Xphi
        # Divergence of off-diagonal angular tensor = T'_theta,phi + cot T_theta,phi
        check(-t.diff(x)-(-M+2)*Xphi)
    print('Odd vector/tensor divergence n=2,3,7,18 OK')
def quotient():
    pairs=list(combinations_with_replacement(I,2))
    def sym(v):return s.Matrix(4,4,lambda i,j:v[pairs.index(tuple(sorted((i,j))))])
    def evolution(n):return s.zeros(n).row_join(s.eye(n)).col_join((-s.eye(n)).row_join(s.zeros(n)))
    def constraint(x):
        H,L=sym(x[:10]),sym(x[10:])
        return (-L[:,0]+s.I*H[:,1]).col_join(H[:,0]+s.I*L[:,1])
    def gauge(x):
        def trrev(a,b):
            d=eye[:,0]*b.T+s.I*eye[:,1]*a.T
            h=d+d.T-G*(G*d).trace()
            return s.Matrix([h[i,j] for i,j in pairs])
        return trrev(x[:4,:],x[4:,:]).col_join(trrev(x[4:,:],-x[:4,:]))
    C=s.Matrix.hstack(*(constraint(b) for b in s.eye(20).columnspace()))
    R=s.Matrix.hstack(*(gauge(b) for b in s.eye(8).columnspace()))
    assert C.rank()==8==R.rank()
    check(C*R);check(C*evolution(10)-evolution(4)*C);check(evolution(10)*R-R*evolution(4))
    print('Constraint and coordinate maps both rank 8, intertwine, compose to zero; wave exponent 10-4-4=2')
def horizon():
    j,D,v,x,r,N=S('j D v x r N')
    Zt=(v*(v-x)-j**2)/(N*D)
    Zr=-(v-x)*j+j*v
    check(Zr-j*x)
    check(s.expand(N*D*Zt).subs(v**2,D+j**2)-D+v*x)
    check(s.expand((v-D)**2-(1-D)*j**2-D*(v-1)**2).subs(v**2,D+j**2))
    check(s.expand((r*v-r)**2+2*r*(1+r*v-r)-r**2*j**2).subs(v**2,1-2/r+j**2))
    d=1-2/r
    for t in (-1,1):
        blown=(1-(1-1/r-t/r)/d)/r
        if t==1:check(blown)
        else:check(s.limit((r-2)*blown,r,2)+1)
    print('Boundary slope, norm gap, unrotated orbit, incoming finite and outgoing pole OK')

def flux():
    # A generic static Schwarzschild base with unrestricted functions
    # j(t,r), psi(t,r). Substitute f^2-j^2=D using r=2/(1-D).
    f,j,jt,jr,xt,xr,x,y=S('f j jt jr xt xr x y')
    D=f*f-j*j
    R=2/(1-D)
    fr=(j*jr+1/R**2)/f
    ft=j*jt/f
    psi1=f*xr-j*xt/D
    scal=-4*(jr-ft/D)*(-j/R)-4*(fr-jt/D)*(f-x)/R+2*(j/R)**2-2*((f-x)/R)**2+2*(y/R)**2-4*y/R*(psi1+y/R)
    div=f*x-1+R*(fr*x-f*y*xr+jt/f-(jt*x-j*y*xt)/D)
    check(s.cancel(R*R*scal/4-div).expand().subs(y*y,1-x*x))
    # Fixed r terminal tangent. Integrate Taylor terms of Q_j to divide
    # by the known root, with jf=-a, R=2/a^2, D=1-a^2.
    a,b,d,L,t=S('a b d L t')
    R=2/a**2
    jj=-a+t*(b*L+d*L**2)
    f2=1-a*a+jj**2
    qj=R*(f2-1-L/R)*(1-s.Rational(3,2)*(f2-1))
    terms=s.integrate(s.expand(qj), (t,0,1)).expand()
    b0=s.solve(terms.coeff(L,1),b)[0]
    d0=s.solve(terms.coeff(L,2).subs(b,b0),d)[0]
    defect=s.expand(f2.subs({b:b0,d:d0,t:1})-(1+L/R)**2)
    check(defect.coeff(L,1));check(R*defect.coeff(L,2)/2-s.Rational(1,12))
    print('Flux from free boost and angle jets; divided tangent r(1-x)/L^2 -> 1/12')
    # W_p from the chain rule, testing the cancellation of the J^-3 pole
    M,Y,al=S('M Y al')
    D=1-2*M/r;K=2*M+c
    mp=-K*al;cp=Y-c*al;Jp=(r+c)*Y/J-J*al
    Wp=-r*c*Y/J**3+(2*mp+cp)/(D*J)+2*mp*K/(r*D**2*J)-K*Jp/(D*J**2)
    num=s.cancel(Wp+(J**2+K**2)*al/(r*D**2*J)).as_numer_denom()[0]
    check(num.expand().subs(J**2,2*r*(M+c)+c**2))
    print('W_J shift derivative pole cancellation OK')

def static_series():
    # Coefficients of z^6 in the proper equations rewritten with r
    # as coordinate. Terms O(z^5) of T do not contribute here.
    t,M,be,A,B=S('t M beta A B')
    D=1-2*M*t
    v=s.sqrt(D+A*t**5)
    lapse2=D+B*t**5
    T=2*M*M*t**4
    ph=1+2*be*T
    P=t*(1-v**2)/(2*v)+be*T*T/(4*ph*t*v)
    dr=lambda f:-t*t*s.diff(f,t)
    residual=[dr(v)-P+(v-1)*dr(ph)/ph,dr(lapse2)*v-2*lapse2*P]
    series=[s.series(e,t,0,7).removeO().expand() for e in residual]
    for e in series:check(e-e.coeff(t,6)*t**6)
    sol=s.solve([e.coeff(t,6) for e in series],(A,B),dict=True)[0]
    check(sol[A]-8*be*M**3);check(sol[B]-8*be*M**3/5)
    print('Quadratic static end v^2 and N^2 r^-5 coefficients',sol)
if __name__=='__main__':extra(torsion());quotient();horizon();flux();static_series()
