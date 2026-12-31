"""Exact identities. All matrix indices run over four spacetime components unless reduced."""
import sympy as s
from sympy import Matrix as M, symbols, diag, eye, zeros, factor

checks=0
def eq(lhs,rhs=0):
    global checks
    diff=lhs-rhs
    for term in (list(diff) if isinstance(diff,s.MatrixBase) else [diff]):
        checks+=1
        if term!=0 and s.cancel(term)!=0:
            raise ArithmeticError(factor(term))

def laws(r,e,p,u,b,g):
    b2=(b.T*g*b)[0]
    return (r*u).row_join((e+p+b2)*u*u.T+(p+b2/2)*g.inv()-b*b.T).row_join(u*b.T-b*u.T)

def principal():
    r,h,T,S,p,c,k,l,X,Y,t,v=symbols('r h T S p c k l X Y t v')
    # Exact first jets of the constrained four-vectors and thermodynamics at rest.
    R,D,x,y,z,i,j,m=symbols('dr ds vx vy vz dx dy dz')
    args=M([R,D,i,j,m,x,y,z])
    g=diag(-1,1,1,1)
    u=M([1,x,y,z])
    b=M([X*x+Y*y,X+i,Y+j,m])
    dp=h*c*R+k*D
    temp=T+k*R/r**2+l*D
    ent=h+dp/r+T*D
    F=laws(r+R,r*h-p+h*R+r*T*D,p+dp,u,b,g)
    V=M([ent/temp-S-D]).col_join(g*u/temp).col_join(g*b/temp)
    eta=-(r+R)*(S+D)*u
    at=dict.fromkeys(args,0)
    dv=V.jacobian(args).subs(at)
    jac=[F[n,:].T.jacobian(args).subs(at) for n in range(4)]
    for n in range(4):
        eq(V.subs(at).T*jac[n],eta.jacobian(args)[n,:].subs(at))
        eq((dv.T*jac[n]).T,dv.T*jac[n])
    # s,p,Bx,By,Bz,vx,vy,vz
    C=eye(8)
    C[:2,:2]=M([[-k/(h*c),1/(h*c)],[1,0]])
    w=r*h
    d=r*l-k**2/(r*h*c)
    B=X**2+Y**2
    W=w+B
    mass=W*eye(3)-M([X,Y,0])*M([[X,Y,0]])
    coupling=M([[1,0,0],[0,0,0],[Y,-X,0],[0,0,-X]])
    A0=diag(d,1/(w*c),1,1,1,mass)
    A1=zeros(8)
    A1[1:5,5:]=coupling
    A1[5:,1:5]=coupling.T
    eq(C.T*dv.T*jac[0]*C*T,A0)
    eq(C.T*dv.T*jac[1]*C*T,A1)
    f=w*(1-t*t*c)
    q=1-t*t
    minors=[d]+[d/(w*c)]*4
    minors.extend([minors[-1]*(f+q*Y**2),minors[-1]*(f*w+q*(f*X**2+w*Y**2))])
    minors.append(minors[-1]*(w+Y**2+q*X**2))
    for n,goal in enumerate(minors,1):
        eq((A0+t*A1)[:n,:n].det(method='domain-ge'),goal)
    # Physical, conservative and GLM determinants directly in conservation variables.
    J=jac[1]-v*jac[0]
    keep=[0,1,2,3,4,7,8]
    P=J.extract(keep,[0,1,3,4,5,6,7])
    alf=W*v**2-X**2
    Q=W*v**4-(B+c*(w+X**2))*v**2+c*X**2
    det=P.det(method='domain-ge')
    eq(det,-h*r*r*T*v*alf*Q)
    eq(J.extract([0,1,2,3,7],[0,1,3,5,6]).det(method='domain-ge'),-h*r*r*T*v*Q)
    eq(J.extract(keep[:5]+[6,7,8],range(8)).det(method='domain-ge'),v*det)
    glm=J.row_join(M([0]*5+[v,1,0,0]))
    eq(glm.det(method='domain-ge'),(1-v*v)*det)
    eq((A1-v*A0).det(method='domain-ge'),d/c*v**2*alf*Q)
    # Stationary conservative at perpendicular propagation.
    steady=J.extract(keep[:5]+[6,7,8],range(8)).subs({X:0,v:0})
    eq(steady.rank(),3)
    eq(steady.extract([0,2,3],[5,0,2]).det()**2,(r*h*c*Y)**2)
    # At the triple root choose v=s, X=sqrt(W)*s, w=W*(1-s^2).
    speed,root=symbols('speed root')
    tri={X:speed*root,Y:0,c:speed**2,h:(1-speed**2)*root**2/r,v:speed}
    # Independent longitudinal + both transverse velocities, with delta s=0.
    basis=M([[r/speed,0,0],[0,0,0],[0,-root,0],[0,0,-root],[1,0,0],[0,1,0],[0,0,1]])
    eq(P.subs(tri)*basis,zeros(7,3))
    # Induction residual is a vector in ker(xi), spanned longitudinally by (1,speed,0,0).
    # At a stationary wave xi=(-speed,1,0,0) the omitted normal is (1,speed,0,0).
    omit=M([0]*5+[1,speed,0,0])
    full=M.vstack(basis[:2,:],zeros(1,3),basis[2:,:])
    eq((full.T*dv.T*J).subs(tri),zeros(3,8))
    # d(b_lower/T) also contains the temperature variation in this boosted direction.
    eq((full.T*dv.T*omit).subs(tri)[0],-speed*root/T-speed*root*k/(r*T**2))
    print('four-flux jets, entropy pairing, 8 Sylvester minors, physical / planar / free / GLM determinants')

def ordering():
    x,c,a,m,b,e,y,z=symbols('x c a mu b e y z')
    L=c+a-c*a*(1-m)
    P=x*x-L*x+c*a*m
    eq(P.subs(x,a*m),-a*a*m*(1-m)*(1-c))
    eq(P.subs(x,1),(1-a)*(1-c))
    eq(P.subs(m,1),(x-c)*(x-a))
    eq(s.discriminant(P,x),(a-c)**2+c*a*(1-m)*(4-2*(c+a))+c*c*a*a*(1-m)**2)
    eq(s.discriminant(P,x).subs({c:a+e*b,m:1-e**2*(y*y+z*z)}).expand().coeff(e,2),
       b*b+4*a*a*(1-a)*(y*y+z*z))
    eq(s.discriminant(P.subs(x,x*x),x),16*c*a*m*s.discriminant(P,x)**2)
    print('interlacing identities, discriminants, normal cone')

def jumps():
    # Gram computations in the formal span of u,b,n (independence unnecessary).
    j,r,X,p,B,b=symbols('j r X p B bn')
    J=j**2
    a=j/r
    G=M([[-1,0,a],[0,B,b],[a,b,1]])
    dot=lambda v,w:(v.T*G*w)[0]
    u,f,n=eye(3).columnspace()
    H=a*f-b*u
    d=a*a*B-b*b
    L=J*X+d
    R=B+d
    K=a*(r*r*X+B)*u-b*f-L*n
    eq(dot(H,n),0)
    eq(dot(K,n),0)
    eq(dot(H,H),d)
    eq(dot(H,u),b)
    eq(dot(K,H),j*r*X*b)
    eq(a*K,L*(u-a*n)-b*H)
    eq(dot(K,K),-J*(r*X)**2-J**2*X**2-(2*J*X+d)*R)
    eq(dot(K,H)**2-d*dot(K,K),L*L*R)
    # Reconstruct the invariant Taub correction without cancelling a zero Alfven factor.
    x,y,U,V,D,P,Q=symbols('x y R1 R2 d p1 p2')
    l=x+D/J
    m=y+D/J
    dp=J*(x-y)+(U-V)/2
    dh2=J*(x*x-y*y)+(2*x+D/J)*U-(2*y+D/J)*V
    corr=((x-y)/2+l)*U+((x-y)/2-m)*V
    eq(dh2-(x+y)*dp,corr)
    eq(corr.subs(U,m**2*V/l**2),(x-y)**3*V/(2*l**2))
    eq(corr.subs({D:-J*x,V:0}),(x-y)*U/2)
    eq(corr.subs({D:-J*y,U:0}),(x-y)*V/2)
    eq(dh2-2*y*(P+dp)+2*x*P,(2*P+dp)*(x-y)+corr)
    # de Hoffmann-Teller flux reduction from the very same tensor law.
    N,Y,W=symbols('N Y W')
    z=N*N+Y*Y
    U0=1+a*a*z/N**2
    vel=M([W,a,a*Y/N,0])
    mag=M([a*z/N,W*N,W*Y,0])
    g=diag(-1,1,1,1)
    def rem(expr):
        return s.rem(expr,W**2-U0,W)
    eq(rem((vel.T*g*vel)[0]),-1)
    eq(rem((mag.T*g*mag)[0]),z)
    eq((vel.T*g*mag)[0],0)
    eq(laws(r,r*r*X-p,p,vel,mag,g)[1,:].applyfunc(rem),
       M([[j,j*r*X*W,J*X+p+(Y**2-N**2)/2,(J*X-N**2)*Y/N,0,-N,0,0,0]]))
    # Gamma-law Weyl and convexity checks (s = 3 log(p/rho^(4/3))).
    S=s.symbols('S')
    pr=s.exp(S/3)*r**s.Rational(4,3)
    h=1+4*pr/r
    T=pr/r
    c=4*pr/(3*r*h)
    eq(pr.diff(r),c*h)
    eq(pr.diff(S),r*r*T.diff(r))
    eq(r*T.diff(S)-pr.diff(S)**2/(r*h*c),pr/4)
    xx=h/r
    eq(xx.diff(r),-h*(1-c)/r**2)
    eq(xx.diff(S),4*pr/(3*r*r))
    eq(xx.diff(r,2),2/r**3+40*pr/(9*r**4))
    eq(pr.diff(r,2),4*pr/(9*r**2))
    eq((h*h-2*xx*pr).diff(S)+2*pr*xx.diff(S),2*h*T)
    eq((h*h-2*xx*pr).diff(r)+2*pr*xx.diff(r),0)
    print('RH Gram invariants, both switches, magnetic Taub term, HT flux and gamma-law convexity')

def geometry():
    g=diag(-1,1,1,1)
    # All 40 independent connection entries. Parallel jets keep frame components fixed.
    def gamma(i,j,k):
        return s.Symbol('G%d%d%d'%(i,min(j,k),max(j,k)))
    A=[M(4,4,lambda i,k:gamma(i,j,k)) for j in range(4)]
    dg=[a.T*g+g*a for a in A]
    for i in range(4):
        for j in range(4):
            for k in range(4):
                eq(g[i,i]*(dg[j][i,k]+dg[k][i,j]-dg[i][j,k])/2,gamma(i,j,k))
    U=M(symbols('U:4'))
    F=M(4,4,lambda i,j:s.Symbol('F%d%d'%(i,j)))
    R=zeros(1,4)
    div=0
    for i,a in enumerate(A):
        tau=(g*dg[i]).trace()/2
        eq(tau,a.trace())
        div+=(tau*U-a*U)[i]
        R+=(tau*F-a*F-F*a.T)[i,:]
    eq(div,0)
    eq(R,-sum(((A[i]*F[i,:].T).T for i in range(4)),zeros(1,4)))
    # Metric derivative at fixed coordinate primitives differs from parallel transport
    # by a state jet. Product rule check after adding flux and coefficient commutators.
    V,Fx,Fe,Ge,dV,dFx,dFe,Se,Sx,dQ=symbols('V Fx Fe Ge dV dFx dFe Se Sx dQ')
    flux=dFx-dFe
    # dQ = V(dFe-Se), dFx=Sx. Differentiate Q + V(Fx-Fe).
    eq((dQ+dV*(Fx-Fe)+V*flux).subs({dQ:V*(dFe-Se),dFx:Sx}),
       dV*(Fx-Fe)+V*(Sx-Se))
    # Timelike Gaussian constraints with induced metric (-++), K=+h'/2.
    t,A0,A1,A2,L,H,Y=symbols('t A0 A1 A2 L H Y')
    R=H-A0*t
    K=M([[Y,L-A1*t,0],[L-A1*t,R/2,0],[0,0,R/2]])
    K=diag(-1,1,1)*K
    eq((K-eye(3)*K.trace())[0,:].diff(t),M([[A0,A1,0]]))
    eq((K.trace()**2-(K*K).trace())/2,-Y*R+R**2/4+(L-A1*t)**2)
    print('40 connection jets, densitized balance cancellation, defect rule, timelike Einstein constraints')

def run():
    principal()
    ordering()
    jumps()
    geometry()
    extensions()
    gauss()
    closure()
    print(checks,'scalar comparisons including zero entries')

def extensions():
    # Gibbs potential and reconstruction of b along a fixed magnetic-flux fiber.
    w,p,B,r,T,S=symbols('w p B r T S')
    eq(r*(w/(r*T)-S)-(w-p+B/2)/T+B/T+r*S,(p+B/2)/T)
    a,z,d=symbols('a z d')
    G=M([[-1,z],[z,d]])
    u,H=eye(2).columnspace()
    b=(H+z*u)/a
    eq((u.T*G*b)[0],0)
    eq(a*b-z*u,H)
    # Exact Schwarzschild tetrad at M=1, r=3, theta=pi/2 in Kerr-Schild coordinates.
    q=s.Rational(1,3)
    g=M([[-q,2*q,0,0],[2*q,5*q,0,0],[0,0,9,0],[0,0,0,9]])
    E=diag(s.sqrt(3),s.sqrt(q),q,q)
    E[0,1]=2*s.sqrt(q)
    eq(E.T*g*E,diag(-1,1,1,1))
    eq(M([[0,s.sqrt(3),0,0]])*E,M([[0,1,0,0]]))
    # Non-exact source one-form in the rough-metric obstruction.
    a,b,da,db,e,p=symbols('a b da db e p')
    g=diag(-1/a**2,b*b,1,1)
    dg=g.diff(a)*da+g.diff(b)*db
    T=diag(a*a*e,p/b**2,p,p)
    eq(-b/a*g.inv()[0,0]*(dg[0,0]*T[0,0]-dg[1,1]*T[1,1])/2,
       e*b*da-p*a*db)
    # Substitution of rest-frame normal components in the covariant quartic.
    X,Y,v,c=symbols('X Y v c')
    B=X*X+Y*Y
    eq(w*(1-c)*v**4-(B+w*c)*v**2*(1-v*v)+c*X**2*(1-v*v),
       (w+B)*v**4-(B+c*(w+X**2))*v**2+c*X**2)
    print('Gibbs potential, causal flux fiber, Kerr-Schild tetrad, source obstruction, covariant quartic')

def gauss():
    # Normal x is index 0 here. On x=0 use g=dx^2+eta+2xK(y)+x^2 D.
    x,*y=symbols('x y0:3')
    coords=[x]+y
    def sym(tag):
        return M(3,3,lambda i,j:s.Symbol(tag+str(min(i,j))+str(max(i,j))))
    K=sym('K')
    L=[sym('L'+str(j)) for j in range(3)]
    dK=sym('D')
    eta=diag(-1,1,1)
    g=diag(1,eta+2*x*(K+sum((a*l for a,l in zip(y,L)),zeros(3)))+x*x*dK)
    at=dict.fromkeys(coords,0)
    inv=g.subs(at)
    # First jet of inverse at the origin.
    ig=inv-inv*(g-inv)*inv
    def lower(i,j,k):
        return (g[i,k].diff(coords[j])+g[i,j].diff(coords[k])-g[j,k].diff(coords[i]))/2
    from functools import lru_cache
    @lru_cache(None)
    def jet(i,j,k):
        return sum(ig[i,a]*lower(a,j,k) for a in range(4))
    @lru_cache(None)
    def G(i,j,k):
        return jet(i,j,k).subs(at)
    def ric(i,j):
        return sum(jet(k,i,j).diff(coords[k]).subs(at)-jet(k,i,k).diff(coords[j]).subs(at)
            +sum(G(k,k,l)*G(l,i,j)-G(k,j,l)*G(l,i,k) for l in range(4)) for k in range(4))
    R=M(4,4,ric)
    Ein=R-inv*(inv*R).trace()/2
    eq(Ein[0,0],((eta*K).trace()**2-(eta*K*eta*K).trace())/2)
    for i in range(3):
        eq(Ein[0,i+1],sum(eta[j,j]*L[j][j,i] for j in range(3))-(eta*L[i]).trace())
    eq(Ein[1:,1:]-Ein[1:,1:].subs(dict.fromkeys(dK,0)),-dK+eta*(eta*dK).trace())
    print('Einstein normal and mixed constraints, invertible tangential evolution block')

def closure():
    # Young telescoping identity, outer-kernel decomposition, and induction linearity.
    t=s.Symbol('t')
    A,B,f,g=[s.Function(q)(t) for q in ['A','B','f','g']]
    eq(B*g.diff(t)-A*f.diff(t),
       (B-A)*g.diff(t)-A.diff(t)*(g-f)+(A*(g-f)).diff(t))
    avg,prod,da,A0=symbols('avg prod da A0')
    eq(prod-A0*da,(prod-avg*da)+(avg-A0)*da)
    U=M(symbols('u0:4'))
    b=M(symbols('b0:4'))
    h=U*b.T-b*U.T
    eq(h+h.T,zeros(4))
    eq(h.diff(b[0],b[1]),zeros(4))
    # Arbitrary parallel tangential direction, zero normal velocity and oblique Lax sign.
    r,w,X,Y,Z,a,W,n,p=symbols('r w X Y Z a W n p')
    B=n*n+Y*Y+Z*Z
    vel=M([W,a,a*Y/n,a*Z/n])
    mag=M([a*B/n,W*n,W*Y,W*Z])
    F=laws(r,w-p,p,vel,mag,diag(-1,1,1,1))
    row=F[1,:].applyfunc(lambda q:s.rem(q,W**2-1-a*a*B/n**2,W))
    eq(row,M([[r*a,w*a*W,w*a*a+p+B/2-n*n,(w*a*a-n*n)*Y/n,
                     (w*a*a-n*n)*Z/n,-n,0,0,0]]))
    U=M([W,0,Y,Z])
    b=M([s.Symbol('b0'),n,s.Symbol('b2'),s.Symbol('b3')])
    contact=laws(r,w-p,p,U,b,diag(-1,1,1,1))
    eq(contact[1,5:],-n*U.T)
    eq(contact[1,1:5],(p+(b.T*diag(-1,1,1,1)*b)[0]/2)*M([[0,1,0,0]])-n*b.T)
    eq(a**2/(1+a**2)-n**2/((1+a**2)*(w+X)),(a**2*(w+X)-n**2)/((1+a**2)*(w+X)))
    # Thermal counterexample in the text.
    s0,K=symbols('s K')
    e=r+K*r**s.Rational(4,3)+r*s0
    p=r*e.diff(r)-e
    eq(e.diff(s0)/r,1)
    eq(p.diff(s0),0)
    eq(p.diff(r),4*K*r**s.Rational(1,3)/9)
    print('source commutators, tangential rotation orbit, contact rows, speed sign, thermal counterexample')
