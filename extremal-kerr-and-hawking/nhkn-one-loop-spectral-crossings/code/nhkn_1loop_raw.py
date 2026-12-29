"""Frame curvature, Ward checks, bundle traces and analytic reductions."""
import itertools as it
import sympy as s
__author__ = "Jannik Schilling"
I=s.I
ir=range(4)
pairs=list(it.combinations(ir,2))
sym=list(it.combinations_with_replacement(ir,2))
eye=s.eye(4)
def require(cond,where):
    if not cond: raise ArithmeticError(str(where))
def check(expr,where='identity'):
    for v in (list(expr) if isinstance(expr,s.MatrixBase) else [expr]):
        if v!=0:
            res=s.cancel(s.factor(v))
            require(res==0,(where,res))
def unit(i,j):
    b=s.zeros(4)
    b[i,j]=1
    return b
def alt(i,j):return unit(i,j)-unit(j,i)
def dot(a,b):return (a.T*b).trace()
def coframe():
    x,y,a,q=s.symbols('x y a q',real=True)
    p=1-x*x
    z=a*a
    G=1+z*x*x
    R=1+z
    P=y*y-1
    k=2*a/R
    root=s.sqrt(G)
    S=s.sqrt(p)
    Y=s.sqrt(P)
    co=s.diag(root*Y,root/Y,root/S,R*S/root)
    co[3,0]=co[3,3]*I*k*(y-1)
    E=s.diag(1/(root*Y),Y/root,S/root,root/(R*S))
    E[3,0]=-I*k*(y-1)*E[0,0]
    check(co*E-eye)
    coords=s.symbols('tau'),y,x,s.symbols('phi')
    def exterior(row):
        return (E.T*s.Matrix(4,4,lambda i,j:row[j].diff(coords[i])-row[i].diff(coords[j]))*E).applyfunc(s.factor)
    A=s.Matrix([I*q*(1-z*x*x)*(y-1)/G,0,0,q*a*p/G])
    F=exterior(A)
    check(F+q*(I*(1-z*x*x)*alt(0,1)+2*a*x*alt(2,3))/G**2,'Maxwell frame')
    C=[-exterior(co.row(i)) for i in ir]
    conn=[s.Matrix(4,4,lambda l,j:s.factor((C[l][i,j]-C[i][j,l]+C[j][l,i])/2)) for i in ir]
    for i in ir:check(conn[i]+conn[i].T,'metric compatibility')
    def d(i,f):
        return E[1,i]*f.diff(y)+E[2,i]*f.diff(x)
    def cov(i,f):
        return (d(i,f)+conn[i]*f-f*conn[i]).applyfunc(s.factor)
    cur={}
    for i,j in pairs:
        w=d(i,conn[j])-d(j,conn[i])+conn[i]*conn[j]-conn[j]*conn[i]
        cur[i,j]=(w-sum((C[l][i,j]*conn[l] for l in ir),s.zeros(4))).applyfunc(s.factor)
        cur[j,i]=-cur[i,j]
    for i in ir:cur[i,i]=s.zeros(4)
    ric=s.Matrix(4,4,lambda i,j:s.factor(sum(cur[k,j][k,i] for k in ir)))
    check(ric-2*((F/q)*(F/q).T-eye*dot(F/q,F/q)/4)*(1-z),'Einstein')
    check(ric.trace())
    DF=[cov(i,F) for i in ir]
    for j in ir:check(sum(DF[i][i,j] for i in ir),'Maxwell')
    for i,j,l in it.combinations(ir,3):check(DF[i][j,l]+DF[j][l,i]+DF[l][i,j],'Bianchi')
    K=s.factor(2*sum(dot(cur[i,j],cur[i,j]) for i,j in pairs))
    J=s.factor(dot(ric,ric))
    w=z*x*x
    num=6*(1-15*w+15*w**2-w**3)-12*(1-z)*(1-10*w+5*w**2)+(1-z)**2*(7-34*w+7*w**2)
    check(K-8*num/G**6,'Riemann squared')
    check(J-4*(1-z)**2/G**4)
    check(dot(F,F)+2*q*q*(1-6*w+w**2)/G**4)
    W=s.factor(K-2*J)
    GB=s.factor(K-4*J)
    check(W-GB-2*J)
    # Exact rational primitive, no integration assumptions at the poles.
    c=s.symbols('c:4')
    U=x*sum(c[i]*x**(2*i) for i in ir)/G**4
    poly=s.Poly(s.together(U.diff(x)-R*G*GB).as_numer_denom()[0],x)
    sol=s.solve(poly.all_coeffs(),c,dict=True)[0]
    U=U.subs(sol)
    check(U.diff(x)-R*G*GB)
    check(U.subs(x,1)-U.subs(x,-1)+16,'Euler')
    # FP and Lorenz representatives tested as frame fields for arbitrary Fourier index.
    n=s.symbols('n',positive=True)
    def dn(i,f):
        return d(i,f)+n*(I*E[0,i]+E[1,i]/P)*f
    B=s.Matrix([I*n/(root*Y),n/(root*Y),0,0])
    def grad(v):
        return s.Matrix.hstack(*[(dn(i,v)+conn[i]*v).applyfunc(s.factor) for i in ir])
    def div(h):
        return sum(((dn(i,h)+conn[i]*h-h*conn[i])[:,i] for i in ir),s.zeros(4,1)).applyfunc(s.factor)
    check(grad(B).trace(),'photon Lorenz')
    H=(B*B.T*G).applyfunc(s.factor)
    check(H.trace(),'Schwarzian trace')
    check(div(H),'Schwarzian divergence')
    check(F*H+H*F,'Schwarzian Maxwell source')
    # Explicit generator, with H_n factored out.
    f=n+y
    fp=1+n*f/P
    xi=co*s.Matrix([I*fp/n,f,0,k*((y-1)*fp-f)/n])
    T=grad(xi)
    check(T+T.T-2*(n*n-1)/n**2*H,'tensor diffeomorphism')
    # i_xi F is a gradient, hence cancellable.
    pot= q*(1-w)*f/(n*G)
    check(-F*xi-s.Matrix([dn(i,pot) for i in ir]),'tensor gauge')
    alpha=s.Function('alpha')(x)
    xi=co[:,3]+alpha*B
    gradxi=grad(xi)
    h=(gradxi+gradxi.T).applyfunc(s.factor)
    check(h.trace(),'rotational trace')
    b=(-F*xi+s.Matrix([dn(i,A[3]) for i in ir])).applyfunc(s.factor)
    check(b-B*(A[3]+q*(1-w)*alpha/G**2),'mixing')
    check(grad(b).trace(),'rotational Lorenz')
    L=-p*G*alpha.diff(x,2)+2*R*x*alpha.diff(x)+2*(1-z)*alpha
    check(div(h)-B*(2*a*R*p-L)/G**2,'rotational harmonic gauge')
    print('PASS 4D frame curvature, all Einstein-Maxwell components, K,J,W2,E4,F2, Euler primitive')
    print('PASS arbitrary n tensor, photon and compensated axial gauge representatives')

def jet():
    # Normal orthonormal frame. An arbitrary real two-form is skew diagonal
    # after rotation. All identities below are polynomial and complexify.
    e,b=s.symbols('e b')
    F=e*alt(0,1)+b*alt(2,3)
    J=F*F.T
    f2=dot(F,F)
    Ric=2*J-eye*f2/2
    W=s.zeros(6)
    for sign,label in [(1,'s'),(-1,'a')]:
        u,v,w,t,z=s.symbols(label+'0:5')
        T=s.Matrix([[u,v,w],[v,t,z],[w,z,-u-t]])
        Q=s.eye(3).col_join(sign*s.Matrix([[0,0,1],[0,-1,0],[1,0,0]]))
        W+=Q*T*Q.T
    cur={(i,i):s.zeros(4) for i in ir}
    for l,(i,j) in enumerate(pairs):
        cur[i,j]=(Ric*alt(i,j)+alt(i,j)*Ric)/2+sum((W[k,l]*alt(*ab) for k,ab in enumerate(pairs)),s.zeros(4))
        cur[j,i]=-cur[i,j]
    check(s.Matrix(4,4,lambda i,j:sum(cur[k,j][k,i] for k in ir))-Ric)
    for i,j,k in it.combinations(ir,3):
        check(cur[i,j][:,k]+cur[j,k][:,i]+cur[k,i][:,j])
    d=s.symbols('d:24')
    df=[sum((d[6*i+k]*alt(*ab) for k,ab in enumerate(pairs)),s.zeros(4)) for i in ir]
    eq=[sum(df[i][i,j] for i in ir) for j in ir]+[df[i][j,k]+df[j][k,i]+df[k][i,j] for i,j,k in it.combinations(ir,3)]
    eliminate=s.solve(eq,d,dict=True)[0]
    require(len(eliminate)==8,'Maxwell jet rank')
    df=[v.xreplace(eliminate) for v in df]
    return F,Ric,cur,df

def bundle():
    F,Ric,C,df=jet()
    hbase=[unit(i,j) if i==j else unit(i,j)+unit(j,i) for i,j in sym]
    def pack(h):return s.Matrix([h[i,j] for i,j in sym])
    def cols(v):return s.Matrix.hstack(*v)
    def mix(h,f):return h*f+f*h-h.trace()*f/2
    def stress(f,g):return -4*(f*g.T+g*f.T)+2*eye*dot(f,g)
    J=F*F.T
    def hh(h):
        riem=s.Matrix(4,4,lambda i,j:sum(C[j,l][i,k]*h[k,l] for k,l in it.product(ir,repeat=2)))
        return Ric*h+h*Ric-2*riem+4*F*h*F.T+dot(F,F)*h-2*eye*dot(J,h)
    def first(i,f):
        U=cols([pack(stress(alt(i,j),f)) for j in ir])
        V=cols([mix(h,f)[i,:].T for h in hbase])
        return s.zeros(10).row_join(U).col_join(V.row_join(s.zeros(4)))
    P=[first(i,F) for i in ir]
    Q=s.diag(cols([pack(hh(h)) for h in hbase]),Ric)
    div=sum((first(i,df[i]) for i in ir),s.zeros(14))
    Q[10:,:10]=div[10:,:10]
    # The field metric includes trace reversal and the relative Maxwell weight.
    G=s.diag(s.Matrix(10,10,lambda i,j:dot(hbase[i],hbase[j])-hbase[i].trace()*hbase[j].trace()/2),8*eye)
    for v in P:check(G*v+v.T*G,'adjoint principal mixing')
    check(G*Q-Q.T*G-G*div,'adjoint potential')
    # Ward: linearized stress under a pure diffeo jet, and Maxwell
    # density variation = Lie derivative of a contravariant density.
    for i,j in it.product(ir,repeat=2):
        A=unit(i,j)   # A_ij = nabla_i xi_j
        h=A+A.T
        f=A*F+F*A.T
        delta=2*(f*F.T+F*f.T-F*h*F.T-dot(F,F)*h/4-eye*(dot(f,F)-dot(J,h))/2)
        check(delta-A*Ric-Ric*A.T,'Einstein Ward')
        check(f-mix(h,F)-(-A.T*F-F*A+A.trace()*F),'Maxwell Ward')
    for k in ir:
        check(sum((C[i,k][:,i] for i in ir),s.zeros(4,1))+Ric[:,k],'FP commutator')
    E=-Q+div/2-sum((v*v for v in P),s.zeros(14))/4
    check(E.trace()-6*dot(F,F),"total derivative")
    trE2=dot(E.T,E)-2*dot(Ric,Ric)
    omega=0
    for i,j in pairs:
        B=C[i,j]
        r=s.diag(cols([pack(B*h-h*B) for h in hbase]),B)
        O=r-(first(j,df[i])-first(i,df[j]))/2+(P[i]*P[j]-P[j]*P[i])/4
        omega+=2*(dot(O.T,O)-2*dot(B.T,B))
    K=2*sum(dot(C[i,j],C[i,j]) for i,j in pairs)
    S=dot(Ric,Ric)
    RFF=2*sum(F[i,j]*dot(C[i,j],F) for i,j in pairs)
    N=sum(dot(f,f) for f in df)
    boundary=N-RFF+S
    Eref=3*K-9*S+3*RFF+9*dot(F,F)**2
    Oref=-5*K+56*S-18*RFF-54*dot(F,F)**2
    for name,val in [('E2',trE2-Eref),('Omega2',omega-Oref)]:
        term=s.expand(val)
        coeff=term.coeff(next(iter(sorted(N.free_symbols,key=str))),2)/s.expand(N).coeff(next(iter(sorted(N.free_symbols,key=str))),2)
        check(s.expand(term-coeff*boundary),name)
        print('PASS',name,'boundary multiple',coeff)
    check(8*(K-S)+180*Eref+30*Oref-398*K-52*S,'a4')
    check(4*(K-S)+180*S-30*K-(-26*K+176*S),'Maxwell')
    print('PASS generic electrovac 14-field harmonic operator, adjoints, Ward jets, triangular FP traces')
    print('PASS reduced 5760*pi^2 a4: scalar 2K-2J, Maxwell -26K+176J, coupled 398K+52J')

def reductions():
    n,u,x,m,t,z=s.symbols('n u x m t z',real=True)
    # Column dominance, with weight 5^j, for the regular Legendre subsystem.
    up=z*n*(n-1)*(n+1)*(n+2)/(2*n+1)/(2*n+3)
    down=(z*n*(n-1)*n/(2*n+1)+2*z*n)*(n-1)/(2*n-1)
    diag=n*(n+1)+2*(1-z)+z*n*(n+1)-up-down
    for end in (0,1):
        gap=(diag-5*up-down/5-1).subs({n:u+2,z:end})
        for poly in s.cancel(gap).as_numer_denom():
            coeff=s.Poly(poly,u).all_coeffs()
            require(all(c>=0 for c in coeff) and coeff[-1]>0,'uniform column bound')
    require(up.subs({z:1,n:192})*s.Rational(2,3)/5**95<s.Rational(1,10**60),'uniform residual')
    # Primitive of the Ricci integral, evaluated symmetrically at the poles.
    a=s.symbols('a',positive=True)
    G=1+a*a*x*x
    primitive=x/(4*G**2)+3*x/(8*G)+3*s.atan(a*x)/(8*a)
    check(primitive.diff(x)-G**(-3))
    W=(1-a*a)**2*(1+a*a)*2*primitive.subs(x,1)
    local=s.Rational(199,90)-s.Rational(137,60)*W
    check(s.limit(local,a,0)-3+s.Rational(241,45))
    check(local.subs(a,1)-2-s.Rational(19,90))
    require(4*s.binomial(223,2)/2**221/(1-s.Rational(51,100))<s.Rational(1,10**60),'series tail')
    # Square the separated spin system at real synchronous frequency.
    p=1-x*x
    A=m*(2-3*t)
    b2=4*m*m*(1-t)*(1-2*t)
    kB=3*m*(1-t)
    common=-3*A*x-2*m*A+A*A*p+2*kB*x+b2*x*x-4*m*m*t*t
    for sign,lin in [(1,6*t-2),(-1,s.Integer(2))]:
        check(common-sign*A*x-(m*m*(5*t*t-6*t-t*t*x*x)+lin*m*x))
    check((2-3*t)**2-4*(1-t)*(1-2*t)-t*t)
    check((m+u*x)**2/p+u*u-m*m-(m*x+u)**2/p)
    check((1-t)*(1-5*t)-(1-6*t+5*t**2))
    # |B'|/m <= sqrt(18) through t=1/5.
    r=s.Rational(1,5)
    check((3-4*t)**2-8*(1-t)*(1-2*t)-1)
    require(8+1/((1-r)*(1-2*r))<18,'derivative')
    require(s.Rational(3376,10000)*9-3>0,'large m')
    # Thermal fixed-charge expansion using epsilon=sqrt(M^2-J^2/M^2-Q^2).
    M,J,Q=s.symbols('M J Q',positive=True)
    eps2=M*M-J*J/M**2-Q**2
    check(eps2.diff(M)-2*(M**2+(J/M)**2)/M)
    # Holomorphic TT tensor on unit hyperbolic disk in (tau,y).
    y=s.symbols('y',positive=True)
    P=y*y-1
    g=s.diag(P,1/P)
    gi=g.inv()
    B=s.Matrix([I,1/P])
    H=B*B.T
    Hstar=H.xreplace({I:-I})
    def dd(i,f):
        if i==0:return I*n*f
        return s.diff(f,y)+n*f/P
    gam=[s.Matrix([[0,y/P],[-y*P,0]]),s.diag(y/P,-y/P)]
    DH=[dd(i,H)-gam[i].T*H-H*gam[i] for i in range(2)]
    check(DH[0][1,:]-DH[1][0,:],'Codazzi')
    norm=dot(gi*Hstar*gi,H)
    check(norm-4/P**2)
    check(dot(gi*Hstar*gi,y*H+P*DH[1]/2)/norm-n/2,'TT projection')
    # At extremality J=aM. Hessian of M_ext as a function of J,Q.
    # implicit partial derivatives avoid nested root simplification
    inv=2*(M**2+(J/M)**2)/M
    def implicit(f,v):
        return f.diff(v)-f.diff(M)*eps2.diff(v)/inv
    h=s.Matrix(2,2,lambda i,j:implicit(-eps2.diff((J,Q)[i])/inv,(J,Q)[j]))
    check(h-h.T)
    ht=h.subs({M:1,J:a})
    check(ht[0,0]-(1-3*a*a)/(1+a*a)**3)
    check(ht[0,1]+a*Q*(3-a*a)/(1+a*a)**3)
    check(s.factor(ht[1,1]).subs(Q**2,1-a*a)-2*a*a*(3-a*a)/(1+a*a)**3)
    det=s.factor(ht.det()).subs(Q**2,1-a*a)
    check(det-a*a*(a*a-3)/(1+a*a)**4,'thermal Hessian')
    print('PASS uniform Legendre and heat tails, endpoint QEF, angular square, bounds and TT lift')

def block_checks():
    l,m,j,t,x,y,c,b=s.symbols('l m j t x y c b',positive=True)
    u,v,w=s.symbols('u v w',positive=True)
    # Eliminate u^2=l-1, v^2=l+2, w^2=l+3 after multiplying the spin blocks.
    def reduce(f):
        f=s.expand(f)
        for var,val in ((u,l-1),(v,l+2),(w,l+3)):
            f=s.rem(f,var**2-val,var)
        check(f,'spherical block rotation')
    out,inc=s.Matrix([v,u]),s.Matrix([-u,v])
    A=s.Matrix([[1,u*v],[u*v,-2]])
    for r in list(A*out-l*out)+list(A*inc+(l+1)*inc):reduce(r)
    for r in ((inc.T*out)[0],out.dot(out)-2*l-1,inc.dot(inc)-2*l-1):reduce(r)
    link=s.Matrix([[-s.sqrt(l)*v,-s.sqrt(l)*u],[w*v,w*u]])
    check(link-s.Matrix([-s.sqrt(l),w])*out.T,'rank one')
    d=(l+s.Rational(1,2))**2
    shift=2*m**2/(l+1)
    check((d+shift)*(d+2*(l+1)-shift)-4*m**2*(1-m**2/(l+1)**2)-d*(d+2*(l+1)))
    # Uniform centrifugal square completion with c^2=1-t^2.
    p=1-x*x
    V=m*c*x+j/c+b*p
    rem=t**2*(m*m*x**4-j*j/c**2)/p-2*j*b/c-b*b*p
    check(s.cancel((m*x+j)**2/p-(m*t*x)**2+2*m*c*b*x-V**2/p-rem).subs(t**2,1-c**2))
    # Positivity of the two test-vector comparisons on 0<t<=3/25.
    end=s.Rational(3,25)
    trial=s.Rational(9,4)+(-24+2*s.Rational(16,5)*8/15)*t+20*t*t
    for gap in (s.Rational(9,4)-12*t-trial,s.Rational(25,4)-54*t+36*t*t-trial):
        f=s.cancel(gap.subs(t,end/(1+y)))
        for part in f.as_numer_denom():
            coeff=s.Poly(part,y).all_coeffs()
            require(all(v>=0 for v in coeff) and coeff[-1]>0,'ground comparison')
    require(-s.Rational(3,8)+s.Rational(1,4)+2*s.sqrt(s.Rational(9,320))<s.Rational(22,100),'dipole trial')
    require(s.Rational(8)+1/(s.Rational(4,5)*s.Rational(3,5))<s.Rational(16,5)**2,'multiplier derivative')
    print('PASS RN block reduction, uniform square completion and global ground comparisons')

if __name__=='__main__':
    block_checks()
    coframe()
    bundle()
    reductions()
