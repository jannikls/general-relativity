"""Exact ingoing Kerr calculation. Coordinates v,r,cos(theta),phi. M=a=1."""
if not __debug__: raise SystemExit("Use unoptimized Python")
__author__ = "Jannik Schilling"
import sympy as S
from itertools import combinations

I = S.I
v,r,u,phi,m = S.symbols("v r u phi m", real=True)
X = v,r,u,phi
Q=1-u**2
W=S.sqrt(Q/2)
P=r*r+1
d=(r-1)**2
z=r-I*u
t=r+I*u
Sigma=r*r+u*u
g=S.Matrix([[-1+2*r/Sigma,1,0,-2*r*Q/Sigma],[1,0,0,-Q],
            [0,0,Sigma/Q,0],[-2*r*Q/Sigma,-Q,0,Q*(P+2*r*Q/Sigma)]])
frame=S.Matrix([[P/2,d/4,0,S.Rational(1,2)],
                [0,-2/Sigma,0,0],[I*W/t,0,-W/t,I/(2*W*t)],
                [-I*W/z,0,-W/z,-I/(2*W*z)]])
eta=S.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,1,0]])
def simp(a):
    return S.factor(S.cancel(a)).subs(S.sqrt(-(u-1)*(u+1)),S.sqrt(Q))
def test(*args):
    for a in args:
        b=S.cancel(a)
        if b!=0:
            b=S.simplify(b)
            if b!=0:
                raise ArithmeticError(b)
def vec(i,f):
    return sum(frame[i,j]*S.diff(f,x) for j,x in enumerate(X))
def bar(e):
    return e.xreplace({I:-I})
def geometry():
    test(*(frame*g*frame.T-eta))
    inv=S.Matrix([[Q,P,0,1],[P,d,0,1],[0,0,Q,0],[1,1,0,1/Q]])/Sigma
    test(*(inv*g-S.eye(4)),g.det()+Sigma**2)
    # Koszul in the null frame using its coordinate commutators.
    dual=(frame*g).applyfunc(simp)
    c=S.MutableDenseNDimArray.zeros(4,4,4)
    for i,j in combinations(range(4),2):
        bracket=S.Matrix([vec(i,frame[j,h])-vec(j,frame[i,h]) for h in range(4)])
        for k,b in enumerate(dual*bracket):
            c[i,j,k]=simp(b)
            c[j,i,k]=-c[i,j,k]
    def dg(i,j,k):
        return simp((c[i,j,k]-c[j,k,i]+c[k,i,j])/2)
    # angular dyad o,iota. Columns of the connection are (a,-b),(c,-a).
    A=[simp((dg(i,2,3)-dg(i,0,1))/2) for i in range(4)]
    B=[-dg(i,0,2) for i in range(4)]
    C=[dg(i,1,3) for i in range(4)]
    print("Koszul (epsilon,gamma,beta,alpha), (kappa,tau,sigma,rho), (pi,nu,mu,lambda)",flush=True)
    print(A,B,C,flush=True)
    omega=[S.Matrix([[a,l],[-b,-a]]) for a,b,l in zip(A,B,C)]
    # Spin curvature, all six 2-planes. Vacuum self-dual block and zero
    # anti-self-dual block imply Ricci flatness and fix the signs.
    def curvature(i,j):
        M,N=omega[i],omega[j]
        coeff=eta*S.Matrix([c[i,j,k] for k in range(4)])
        F=N.applyfunc(lambda a:vec(i,a))-M.applyfunc(lambda a:vec(j,a))+M*N-N*M
        for k in range(4):
            F-=omega[k]*coeff[k]
        return F.applyfunc(simp)
    psi=-1/z**3
    for i,j in combinations(range(4),2):
        F=curvature(i,j)
        print("curvature",i,j,list(F),flush=True)
        target={(0,1):S.diag(psi,-psi),(2,3):S.diag(-psi,psi),
                (0,2):S.Matrix([[0,psi],[0,0]]),(1,3):S.Matrix([[0,0],[psi,0]])}
        test(*(F-target.get((i,j),S.zeros(2))))
    return A,B,C

def master(A,B,C,s):
    # Derivative symbols are formal. Product rules include coefficients
    # multiplying each derivative, including mixed second derivatives.
    p=S.symbols("T R U F")
    T,R,U,F=p
    ep,ga,be,al=A
    ka,ta,si,ro=B
    pi,nu,mu,la=C
    f=z**4/16
    L=[(j,1) for j in range(4)]
    if s==2:
        L=[(1,1),(0,1),(3,-1),(2,-1)]
        ep,ga,be,al=-ga,-ep,al,be
        ro,ta,mu,pi=-mu,pi,-ro,ta
        f=S.Integer(16)
    def sym(j):
        a,b=L[j]
        return b*sum(frame[a,i]*p[i] for i in range(4))
    def deriv(j,h):
        a,b=L[j]
        return b*vec(a,h)
    def first(j,c,h):
        return deriv(j,h)+(sym(j)+c)*h
    a=4*mu+bar(mu)+3*ga-bar(ga)
    b=3*al+bar(be)+4*pi-bar(ta)
    c=4*ep-ro
    e=4*be-ta
    h=1/f
    # Casimir operator from the last two Bianchi equations and shear.
    op=first(1,a,first(0,c,h))-first(3,b,first(2,e,h))+3*h/z**3
    target=(d*R**2+(2*(1-s)*(r-1)+2*P*T+2*F)*R+Q*U**2-2*u*U+
            (F+I*s*u)**2/Q-s+(Q*T+2*F+2*(1-2*s)*r-2*I*s*u)*T)
    for k in S.Poly(-2*Sigma*f*op-target,*p,domain="EX").coeffs():
        test(k)
    # Background commutator and type D curvature gradient terms
    check=first(3,b,first(1,2*ga+4*mu,S.Integer(1)))-first(1,a,first(3,2*al+4*pi,S.Integer(1)))
    for k in S.Poly(check,*p,domain="EX").coeffs():
        test(k)
    psi=-1/z**3
    test(deriv(1,psi)+3*mu*psi,deriv(3,psi)+3*pi*psi)
    n,E=S.symbols("n E")
    wave=target.subs({F:I*m,T:-I*m/2})
    ang=Q*U**2-2*u*U-(m+s*u)**2/Q+s+(m*u/2)**2-s*m*u+E-s*(s+1)
    q=(n-s+S.S.Half-I*m)**2+7*m**2/4-S.S.One/4-E
    x=r-1
    test(wave.subs(R,n/x)-n-ang-q-I*m*(2*s-1-n)*x)
    test(target.subs({F:I*m,T:T-I*m/2})-wave-
         T*(2*P*R+Q*(T-I*m)+2*I*m+2*(1-2*s)*r-2*I*s*u))
    print("Bianchi decoupling, direct EF master, corotating jets spin",s,"PASS",flush=True)

def vacuum():
    # Build spin curvature and Bianchi equations with independent derivative
    # symbols. D,N,d,b are along l,n,m,mbar. Bars include index exchange.
    A=S.symbols('ep ga be al')
    B=S.symbols('ka ta si ro')
    C=S.symbols('pi nu mu la')
    ep,ga,be,al=A
    ka,ta,si,ro=B
    pi,nu,mu,la=C
    p=S.symbols('p0:5')
    p0,p1,K,Y,Z=p
    def cc(x):
        return S.Symbol(str(x)+'B')
    def dd(i,x):
        return S.Symbol('DNdb'[i]+'_'+str(x))
    def mats(i):
        a,b,c=A[i],B[i],C[i]
        j=[0,1,3,2][i]
        ac,bc,lc=map(cc,(A[j],B[j],C[j]))
        return S.Matrix([[a+ac,0,lc,c],[0,-a-ac,-b,-bc],
                         [-bc,c,a-ac,0],[-b,lc,0,ac-a]])
    def bracket(i,j):
        return mats(i)[:,j]-mats(j)[:,i]
    def F(i,j):
        def M(k):
            return S.Matrix([[A[k],C[k]],[-B[k],-A[k]]])
        return (M(j).applyfunc(lambda a: a.as_coeff_Mul()[0]*dd(i,a.as_coeff_Mul()[1]))
                -M(i).applyfunc(lambda a: a.as_coeff_Mul()[0]*dd(j,a.as_coeff_Mul()[1]))
                +M(i)*M(j)-M(j)*M(i)-sum((q*M(k) for k,q in enumerate(bracket(i,j))),S.zeros(2)))
    def cov(i,k):
        return (dd(i,p[k])+(2*k-4)*A[i]*p[k]-k*C[i]*p[k-1]+
                ((4-k)*B[i]*p[k+1] if k<4 else 0))
    def bi(k):
        return cov(0,k+1)-cov(3,k),cov(1,k)-cov(2,k+1)
    U=4*ep-ro
    V=2*al+4*pi
    J=3*al+cc(be)+4*pi-cc(ta)
    H=4*mu+cc(mu)+3*ga-cc(ga)
    T=4*be-ta
    G=2*ga+4*mu
    shear=F(1,3)[0,1]+Z
    test(bi(3)[0]-(dd(0,Z)+U*Z-dd(3,Y)-V*Y+3*la*K),
         bi(3)[1]-(dd(1,Y)+G*Y-dd(2,Z)-T*Z-3*nu*K),
         shear-(dd(1,la)-dd(3,nu)+(H-3*mu)*la-(J-3*pi)*nu+Z))
    # Coefficient order two for arbitrary perturbations, both spin frames.
    # X1_f is variation of a vector field acting on scalar f.
    def variation(expr):
        eps=S.Symbol('eps')
        vals={}
        for i in range(4):
            for f in (*A,*B,*C,*p):
                vals[dd(i,f)]=dd(i,f)+eps*(dd(i,S.Symbol(str(f)+'1'))+
                                              S.Symbol('DNdb'[i]+'1_'+str(f)))+eps**2*S.Symbol('DNdb'[i]+'1_'+str(f)+'1')
        for x in (*A,*B,*C,*p,*map(cc,A+B+C)):
            vals[x]=x+eps*S.Symbol(str(x)+'1')
        return S.expand(expr.xreplace(vals)).coeff(eps,2)
    for i,e in enumerate((*bi(3),shear)):
        print("quadratic residual",i,variation(e))
    # Apply N+H and b+J, subtract 3K times shear. Surviving
    # first derivative commutator, after eliminating the N Y and b Y terms.
    deriv=S.Matrix([dd(i,Y) for i in range(4)])
    comm=bracket(3,1).dot(deriv)+(J-V)*dd(1,Y)+(G-H)*dd(3,Y)
    test(comm-la*dd(2,Y)+nu*dd(0,Y))
    def solve(expr,der):
        return S.solve(expr,der)[0]
    Npi=solve(F(0,1)[0,1]-Y,dd(1,pi))
    Nal=solve(F(1,3)[0,0]+Y,dd(1,al))
    NK=solve(bi(2)[1],dd(1,K))
    cod=solve(F(2,3)[0,1]+Y,Y)
    # At H intrinsic Kerr and the Kerr trace. n geodesic, gamma,tau
    # fixed. Introduce the deviation of the transverse shear only.
    a=S.Symbol('eps')
    changes={la:a*la,Y:a*Y,dd(2,Y):a*dd(2,Y),dd(2,la):a*dd(2,la),
             nu:0,si:0,ka:0,ro:0,ep:0,p1:0,Z:a*Z}
    def at(e,k):
        return S.expand(e.xreplace(changes)).coeff(a,k)
    test(at(cod,1)+dd(2,la)-(cc(al)-3*be)*la)
    NU=4*solve(F(0,1)[0,0]-K,dd(1,ep))-solve(F(1,3)[1,0]-K,dd(1,ro))
    # F(n,b) lower left is +K and contains -N rho.
    test(at(NU,1))
    quad=at(comm+(2*dd(3,ga)+4*dd(3,mu)-2*Nal-4*Npi-H*V+J*G)*Y+
            3*la*(NK+3*mu*K),2)
    test(quad-4*la*(dd(2,Y)+(2*be+cc(pi))*Y)-6*Y**2)
    print("exact quadratic NP remainder",quad,"PASS",flush=True)

    # Generator shear and expansion in a horizon-adapted frame.
    # Twist free, kappa = 0 ON the null surface. Its tangential
    # derivatives vanish, even though its transverse derivative can survive.
    horizon={ka:0,cc(ka):0,dd(2,ka):0,dd(3,ka):0,cc(ro):ro}
    shear_l=S.expand((-F(0,2)[1,0]-p0).xreplace(horizon))
    trace_l=S.expand((-F(0,3)[1,0]).xreplace(horizon))
    print("optical residuals",shear_l,trace_l,flush=True)
    test(trace_l-dd(0,ro)+ro**2+si*cc(si)+(ep+cc(ep))*ro,
         shear_l-dd(0,si)+2*ro*si+(3*ep-cc(ep))*si+p0)
    # First-order tetrad lift in l-radiation gauge. n1=P l+J m+Kbar b,
    # m1=B b, b1=C m. Variables are the actual frame coefficients.
    P0,J0,L0,B0,C0=S.symbols("p j k b c")
    E=S.Matrix([[0,0,0,0],[P0,0,J0,L0],[0,0,0,B0],[0,0,C0,0]])
    h=-(E*eta+eta*E.T)
    test(*h[0,:],h[2,3],h[1,1]-2*P0,h[1,3]+J0,h[3,3]+2*C0)
    from functools import lru_cache
    @lru_cache(None)
    def dc(i,j):
        # Differentiate the frame transformation before contracting.
        q=S.Matrix([(dd(i,E[j,k]) if E[j,k]!=0 else 0)-
                    (dd(j,E[i,k]) if E[i,k]!=0 else 0) for k in range(4)])
        q+=sum((E[i,k]*bracket(k,j)+E[j,k]*bracket(i,k) for k in range(4)),S.zeros(4,1))
        return S.expand(q-E.T*bracket(i,j)).xreplace(
            {ka:0,si:0,nu:0,la:0,cc(ka):0,cc(si):0,cc(nu):0,cc(la):0})
    def dg(i,j,k):
        def low(a,b,c):return (eta*dc(a,b))[c]
        return S.expand((low(i,j,k)-low(j,k,i)+low(k,i,j))/2)
    result=[]
    for i in range(4):
        result.extend([S.expand((dg(i,2,3)-dg(i,0,1))/2),-dg(i,0,2),dg(i,1,3)])
    # These are also a machine-readable derivation of the numerical lift.
    for name,e in zip("ep ka pi ga ta nu be si mu al ro la".split(),result):
        print("lift",name,"=",e)
    print("unrestricted optics and IRG frame variation PASS")

    # Generate NumPy straight-line expressions for the full linear curvature.
    # Single letter D,N,d,b denotes X_i, an uppercase suffix B conjugation,
    # suffix 1 first order. dc above is independent of the spin curvature.
    def emit(s): print("py "+s)
    emit('"""Generated from the frame commutators in aretakis_r2_raw.py."""')
    emit('__author__ = "Jannik Schilling"')
    emit('def lift(bg,frame,bar,der,dbg):')
    names='ep ka pi ga ta nu be si mu al ro la'.split()
    constants='ep ga be al ta ro pi mu'.split()
    emit('    '+','.join(constants)+'=bg')
    emit('    '+','.join(x+'B' for x in constants)+'=(x.conj() for x in bg)')
    emit('    p,j,k,b,c=frame')
    parity=dict(zip(names,[0,1,1,0,1,1,1,0,0,1,0,0]))
    parity.update(dict(p=0,j=1,k=1,b=0,c=0))
    def code(expr,order):
        for x in sorted(expr.free_symbols,key=str):
            if '_' in str(x):
                i,f=str(x).split('_')
                index='DNdb'.index(i)
                op='der' if not order or f.endswith('1') else 'dbg'
                arg=str(parity[f.rstrip('1')]) if op=='der' else repr(f)
                emit(f'    {x}={op}({index},{f},{arg})')
        return str(expr)
    for name,e in zip(names,result):
        val=code(e,False)
        emit(f'    {name}1={val}')
        emit(f'    {name}B1=bar({name}1)')
    def lin(expr):
        eps=S.Symbol('eps')
        vals={}
        for i in range(4):
            for f in (*A,*B,*C):
                vals[dd(i,f)]=dd(i,f)+eps*(dd(i,S.Symbol(str(f)+'1'))+
                                              sum(E[i,k]*dd(k,f) for k in range(4)))
        for x in (*A,*B,*C,*map(cc,A+B+C)):
            vals[x]=x+eps*S.Symbol(str(x)+'1')
        drop={ka,nu,si,la}
        zero={x:0 for x in (*drop,*map(cc,drop),*(dd(i,x) for i in range(4) for x in drop))}
        for x in (ka,ro,ep):
            zero[S.Symbol(str(x)+'1')]=zero[S.Symbol(str(x)+'B1')]=0
        return S.expand(S.expand(expr.xreplace(vals)).coeff(eps,1).xreplace(zero))
    for i,j in combinations(range(4),2):
        f=F(i,j)
        for tag,e in zip('acl',[f[0,0],f[0,1],f[1,0]]):
            val=code(lin(e),True)
            emit(f'    f{i}{j}{tag}={val}')
    emit('    K,Y,Z,P0,P1=f01a,f01c,-f13c,-f02l,-f01l')
    emit('    err=(f02a-P1,f02c-K,f13a+Y,f13l-K,f23a+K,f23c+Y,f23l-P1,')
    emit('         f03a,f03c,f03l,f12a,f12c,f12l)')
    emit('    return ('+','.join(x+'1' for x in names)+'),(P0,P1,K,Y,Z),err')

def radiative_balance():
    # Optical determinant check, allowing arbitrary screen deformation.
    a,b,c,e,g,h=S.symbols('a b c e g h',real=True)
    s=S.Symbol('s',real=True)
    q=S.eye(2)+s*S.Matrix([[a,b],[b,c]])+s**2*S.Matrix([[e,g],[g,h]])
    area=S.sqrt(q.det()).series(s,0,3).removeO()
    test(area.coeff(s,1)-(a+c)/2,area.expand().coeff(s,2)-(e+h)/2+(a-c)**2/8+b*b/2)
    T=S.Symbol('T')
    x=S.Symbol('x')
    flux=S.Function('flux')
    theta=S.integrate(flux(x),(x,v,T))
    growth=S.Integral((x-v)*flux(x),(x,v,T))
    test(theta.diff(v)+flux(v),growth.diff(v)+theta)
    # Adjoints are bilinear. L+^t=L- in dv dr du dphi, with boundary
    # terms removed. This checks the potential rescaling in this frame.
    f=S.Function('F')(*X)
    def L(sp,adj):
        co={(r,r):d,(v,r):2*P,(phi,r):2,(r,):2*(1-sp)*(r-1),
            (u,u):Q,(u,):-2*u,(phi,phi):1/Q,(phi,):2*I*sp*u/Q,
            (v,v):Q,(v,phi):2,(v,):2*(1-2*sp)*r-2*I*sp*u,():-sp-sp**2*u**2/Q}
        return sum(((-1)**len(key)*S.diff(c*f,*key) if adj else c*S.diff(f,*key))
                   if key else c*f for key,c in co.items())
    test(L(2,True)-L(-2,False))
    weight=S.sqrt(15)*Q/4
    test((Q*weight.diff(u)).diff(u)+(2-4*u**2/Q)*weight,
         S.integrate(weight**2,(u,-1,1))-1)
    # A null spinor rotation, first-order displacement and spin-boost.
    Y,K,Z,R,xi,V,boost,rho,X0,B0=S.symbols("Y K Z R xi V boost rho X0 B0")
    def completed(y,w,dx,db):
        return w-2*y**2/(3*K)-dx*V-db*Z
    test(completed(Y+3*rho*K,R+4*rho*Y+6*rho**2*K+xi*V+boost*Z,
                   X0+xi,B0+boost)-completed(Y,R,X0,B0))
    # Pure rotated Kerr example in the projected charge, b=sin(theta)
    # in the azimuthal spin frame. f*6b^2*K=-3zQ/8.
    pure=-3*z*Q/8
    drift=S.integrate((weight*(4*pure.diff(r)+(10+4*I*u)*pure)).subs(r,1),(u,-1,1))
    if drift==0:raise ArithmeticError("rotation check")
    print("raw Kerr charge after null rotation",drift)
    print("area determinant, affine optics kernel, adjoint, horizon projector, compensated charge PASS")

def projection():
    # Compare directly with the pre-integration-by-parts expression.
    b=1-I*u
    h=1+I*u
    M=1+u**2
    L=S.Function('L')(u)
    def d1(x,j,s):
        return -Q*x.diff(u)-(j*M/2+s*u)*x
    def az(x,j):
        return (-W*x.diff(u)-j*M*x/(4*W))/h
    beta=u/(4*W*h)
    pb=-I*W/h**2
    Y=-(az(h*L,m)+(4*beta-pb)*h*L)
    test(Y+d1(L,m,-2)/(2*W))
    test(az(Y,m)+(2*beta+pb)*Y+d1(h*d1(L,m,-2),m,0)/(2*Q*h**2))
    x,y=S.Function('X')(u),S.Function('Y')(u)
    dx,dy=d1(x,m,-2),d1(y,-m,-2)
    original=b**5*(-4*(x*d1(h*dy,-m,0)+y*d1(h*dx,m,0))+12*h*dx*dy)
    reduced=20*(h*b**5*dx*dy+Q**2*b**3*(4*h-b)*x*y)
    div=4*b**5*Q*h*(x*dy+y*dx)-20*I*Q**2*h*b**4*x*y
    test(original-reduced-div.diff(u))
    for j,expect in enumerate([-S.Rational(40,143),-S.Rational(120,1001),S.Rational(20,1001)]):
        # l=2 spherical comparison including the synchronous phase
        a,c=2-j,2+j
        w1=-S.Rational(a,2)*(1+u)+S.Rational(c,2)*(1-u)
        w2=-S.Rational(c,2)*(1+u)+S.Rational(a,2)*(1-u)
        p,q=-w1-j*M/2+2*u,-w2+j*M/2+2*u
        norm=S.integrate((1-u)**a*(1+u)**c,(u,-1,1))
        val=5*Q**2*(h*b**5*p*q+Q**2*b**3*(4*h-b))/8
        test(S.integrate(val.expand(),(u,-1,1))/norm-expect)
    # Uncompactified coefficients of the bulk experiment, before inversion.
    a,c,y,j=S.symbols('M c y j')
    h=2+4*a/r
    delta=(r-a)**2
    Pm=r**2+a**2
    fac=a/r
    dr=c/r**2
    B=6*(r-a)+2*I*m*a
    mix=2*(Pm-delta*h)
    test(delta*h*h-2*Pm*h-a*a*h*(-8+4*fac),
         mix*dr-c*(-2+14*fac**2-8*fac**3),
         delta*dr**2-c**2*(1-fac)**2/r**2,
         delta*(-2*dr*y-2*dr/r)+B*dr-
         (-2*c*(1-fac)**2*y+c/r*(-2*(1-fac)**2+6*(1-fac)+2*I*m*fac)),
         2*delta/r**2-B/r+4-2*fac**2-(2-2*I*m)*fac,
         2*I*m*a+10*r-delta*h.diff(r)-B*h-mix/r-
         a*(12*fac**2-2*I*m-8+(2-8*I*m)*fac))
    print("Hyperboloidal operator along the extremal mass family PASS")
    print("Codazzi, polarization, integration by parts and spherical controls PASS")

if __name__=="__main__":
    vacuum()
    radiative_balance()
    projection()
    abc=geometry()
    for spin in (-2,2):
        master(*abc,spin)
