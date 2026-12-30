"""Exact multiplier identities. Componentwise jets avoid storing the tensor powers."""
import sys
sys.dont_write_bytecode=True
if not __debug__:raise RuntimeError('use an unoptimized interpreter')
from math import comb
from itertools import product
import sympy as sp
from sympy import I,Matrix,eye,diag,zeros,sqrt,symbols,Rational

def zero(name,*terms):
    for term in terms:
        for x in (term if isinstance(term,sp.MatrixBase) else [term]):
            if x!=0 and sp.expand(x)!=0 and sp.cancel(x)!=0:raise ArithmeticError((name,x))
    print('PASS',name)

def elementary(n,a,b):return eye(n)[:,a]*eye(n)[:,b].T

def symbols_real(names):return symbols(names,real=True)

def principal(x):
    def pair(i):return elementary(4,0,i)+elementary(4,i,0)
    return [int(i==1)*x*eye(8)+diag(-pair(i),pair(i)/sqrt(3)) for i in range(1,4)]

def flux(top,normal,cross,w,chi):
    """Hermitian matrix in the undifferentiated modal data.
    top yields (D_I, positive row metric G) for each ordered word.
    cross yields (left, coefficient incl. row metric, right) for each
    extracted divergence in the radial direction. The supplied maps already
    include angular projection, multiplicities and the two independent speeds.
    """
    W=zeros(top[0][0].cols)
    for D,G in top:W+=D.adjoint()*G*normal*D
    for A,H,B in cross:
        F=A.adjoint()*H*B
        W+=chi*(F+F.adjoint())
    return w*W

def prolong(D,derivative,connection,evolution):
    """Jet of a modal map. derivative includes the derivative of its coefficients."""
    return derivative+connection*D+D*evolution

def spin(ell):
    """Anti-Hermitian rotation generators. First axis is the radial one."""
    n=2*ell+1
    J1=diag(*range(-ell,ell+1))
    up=zeros(n)
    for i,m in enumerate(range(-ell,ell)):
        up[i+1,i]=sqrt(ell*(ell+1)-m*(m+1))
    return (-I*J1,-I*(up+up.T)/2,(up.T-up)/2)

def vector_spin():
    return tuple(Matrix(3,3,lambda j,k:sp.LeviCivita(i,k,j)) for i in range(3))

def add_index(S):
    """Add an outer spatial derivative index."""
    kron=sp.kronecker_product
    return tuple(kron(a,eye(b.rows))+kron(eye(3),b) for a,b in zip(vector_spin(),S))

def transverse(S,D,R,Rz):
    """Angular covariant derivatives on row-major flattened harmonic maps."""
    kron=sp.kronecker_product
    def move(i):
        return (Rz*kron(S[i],eye(D[i].rows))-kron(eye(S[i].rows),D[i].T))/R
    return move(2),-move(1)

def ordinary(B,A,S,D,x,s,R,Rz):
    """Radial evolution on the regular part of the interval. Use full Y here."""
    unit=eye(D[0].rows)
    def lift(a):return sp.kronecker_product(a,unit)
    angular=transverse(S,D,R,Rz)
    rhs=lift(B-s*eye(B.rows))-sum((lift(a)*t for a,t in zip(A[1:],angular)),zeros(B.rows*unit.rows))
    return lift((x*eye(B.rows)+A[0]).inv())*rhs

def ordered_step(F,Fz,S,D,J,R,Rz):
    """All next jet rows, for a radially parallel frame. Fz differentiates F alone."""
    a,b=transverse(S,D,R,Rz)
    return Matrix.vstack(prolong(F,Fz,zeros(F.rows),J),a*F,b*F),add_index(S)

def harmonics():
    R,Rz,x,s=symbols('R Rz x s',real=True,nonzero=True)
    for l in (0,1,2,3):
        D=spin(l);n=2*l+1
        S=(zeros(1),)*3
        J=ordinary(zeros(1),S,S,D,x,s,R,Rz)
        F=eye(n)[:,l:l+1]
        A,Sp=ordered_step(F,zeros(n,1),S,D,Matrix([[-s/x]]),R,Rz)
        isotropy=sp.kronecker_product(Sp[0],eye(n))-sp.kronecker_product(eye(3),D[0].T)
        zero('harmonic lift ell='+str(l),D[0]*D[1]-D[1]*D[0]-D[2],
             J*F+s*F/x,isotropy*A,(A.adjoint()*A)[0]-s**2/x**2-l*(l+1)/R**2)

def waves():
    x,y,f,w,t,omega,sigma,xi,q=symbols_real('x y f w slope omega sigma xi q')
    P=principal(x);N=P[0]
    G=diag(eye(4),f**2*eye(4))
    zero('two speeds and transport', (y*eye(8)-N).det()-
         (y-x)**4*((y-x)**2-1)*((y-x)**2-Rational(1,3)))
    zero('commuting inner metrics',*(G*p-p.adjoint()*G for p in P))
    gram=sum((p[:4,:4]*p[:4,:4].T for p in P),zeros(4))
    zero('gradient Gram',gram-(1+x*x)*eye(4)-2*elementary(4,0,0)+
         2*x*(elementary(4,0,1)+elementary(4,1,0)),
         (y*eye(2)-gram[:2,:2]).det()-(y-2-x*x)**2+1+4*x*x)
    # Independent Hermitian test, with radial log slope -2t.
    U=Matrix(symbols('u0:8'));V=Matrix(symbols('v0:8'))
    dU=Matrix(symbols('a0:8'));dV=Matrix(symbols('b0:8'))
    B=Matrix(8,8,symbols('m0:64'))
    div=sp.Symbol('div')
    rhs=V.T*G*((sigma+I*omega)*U+N*dU-B*U)+((sigma-I*omega)*V+N*dV-B*V).T*G*U
    lhs=dV.T*G*N*U+V.T*G*N*dU+V.T*G*(div*eye(8)-2*t*N)*U
    bulk=V.T*((2*sigma-div)*G+2*t*G*N-G*B-B.T*G)*U
    zero('weighted divergence and reciprocal scale',w*(rhs-lhs-bulk),q*(rhs-lhs-bulk))
    # A two-speed instance of the general pullback, evaluated off both cones.
    angular=sp.diag(*([xi]*8))
    J=N.inv()*(angular-(sigma+I*omega)*eye(8))
    F=prolong(eye(8),zeros(8),zeros(8),J)
    W=flux([(F,G)],N,[(eye(8),P[1],F)],w,t)
    zero('complex mode pullback',N*F-angular+(sigma+I*omega)*eye(8),
         W-W.adjoint(),N*F.subs(xi,1/q)-eye(8)/q+(sigma+I*omega)*eye(8))
    v,p,h=symbols('v p h')
    zero('time square',((sigma+I*omega)*h)*((sigma-I*omega)*h)-(sigma**2+omega**2)*h*h,
         (v-x*p)**2-v**2+2*x*v*p-x*x*p*p)

def rotation():
    def rot(i):return Matrix(3,3,lambda j,k:sp.LeviCivita(i,j,k))
    U=Matrix(3,3,symbols('h0:9'))
    zero('Casimir one and two slots',sum((-rot(i)*rot(i) for i in range(3)),zeros(3))-2*eye(3),
         sum((rot(i)*U*rot(i).T for i in range(3)),zeros(3))-eye(3)*U.trace()+U.T)
    A,C,R,x=symbols_real('A C R x')
    X=diag(1,A,A)
    zero('orbit rotation rates',*(rot(i).T+rot(i) for i in range(3)),X*X-diag(1,A*A,A*A),
         (R*C/x)*x-R*C)
    # Curvature operator on one slot, plus the Ricci contraction.
    k,l=symbols_real('K KT')
    table=[[0,k,k],[k,0,l],[k,l,0]]
    def cur(i,j):return table[i][j]*(elementary(3,i,j)-elementary(3,j,i))
    zero('sectional and radial curvature Gram matrices',
         sum((cur(i,j).T*cur(i,j) for i,j in product(range(3),repeat=2)),zeros(3))-
         diag(4*k*k,2*(k*k+l*l),2*(k*k+l*l)),
         sum((cur(i,0).T*cur(i,0) for i in range(3)),zeros(3))-diag(2*k*k,k*k,k*k))
    T=Matrix(3,3,lambda i,j:sum((cur(i,p)*U[p,:].T)[j] for p in range(3)))
    zero('divergence contraction',T-Matrix(3,3,lambda i,j:
         sum(table[i][p]*U[p,p] for p in range(3)) if i==j else -table[i][j]*U[j,i]))

def centre_obstruction():
    k,D,c=symbols_real('k D c')
    mu=Rational(-1,1000)+k/2-Rational(3,4)
    B=Matrix([[Rational(1,2),-2*sqrt(2)*D/(3*c)],[-8*c/sqrt(2),0]])
    gauge=Matrix([[-1/sqrt(2),0]])
    v=Matrix([1,-1])
    q=mu*eye(2)-(B+B.T)/2+12*gauge.T*gauge
    zero('central velocity and metric block',
         (v.T*q*v)[0]-2*mu-Rational(11,2)+2*sqrt(2)*(D/(3*c)+2*c))
    # D=3(1+n(0))/8 with n(0)>22, and 24/25 < c <= 1.
    if not (2*mu.subs(k,8)+Rational(11,2)<12<
            2*Rational(7,5)*(Rational(23,8)+2*Rational(24,25))):
        raise ArithmeticError('order through 8')
    m=9+3
    if not m*m+m*(m+1)>16*17:raise ArithmeticError('angular denominator')
    print('PASS obstruction for the stated sufficient tests at ell=16')

def hodge():
    K,T,d,r,s=symbols_real('K KT diff Ar Cr')
    h=diag(T,K,K)
    # Both ordered plane indices of the curvature are dualized in 3D.
    expected=((0,K,K),(K,0,T),(K,T,0))
    def entry(i,p,j,l):
        return sum(sp.LeviCivita(i,p,a)*sp.LeviCivita(j,l,a)*h[a,a] for a in range(3))
    zero('spatial curvature by Hodge duality',*(entry(i,p,j,l)-expected[i][p]*(
        int(i==j and p==l)-int(i==l and j==p)) for i,p,j,l in product(range(3),repeat=4)))
    A=[elementary(3,i,0)-elementary(3,0,i) for i in [1,2]]
    B=[elementary(3,i,0)+elementary(3,0,i) for i in [1,2]]
    zero('transverse Hodge derivative',*(a*h-h*a-(T-K)*b for a,b in zip(A,B)))
    strain=[diag(r,s,s),d*B[0],d*B[1]]
    zero('symmetric strain Gram',*(m-m.T for m in strain),
         sum((m.T*m for m in strain),zeros(3))-diag(r*r+2*d*d,s*s+d*d,s*s+d*d))
    z=sp.Symbol('z',real=True)
    U=Matrix([sp.Function('u%d'%i)(z) for i in range(3)])
    V=Matrix([sp.Function('v%d'%i)(z) for i in range(3)])
    M=Matrix(3,3,lambda i,j:sp.Function('m%d%d'%(i,j))(z))
    M=M+M.T
    zero('strain divergence after polarization',
         (V.T*M*U).diff(z)-V.diff(z).T*M*U-(U.diff(z).T*M*V).T-V.T*M.diff(z)*U)

def gauge():
    def boost(i):return elementary(4,0,i)+elementary(4,i,0)
    def rot(i):return elementary(4,i,1)-elementary(4,1,i)
    b,F,G=symbols_real('b F G')
    S=diag(-1,1,1,1)
    H=Matrix(4,4,symbols('h0:16'));H=H+H.T
    L=[-T.T*H-H*T for T in (b*boost(1),F*boost(1),G*boost(2)+b*rot(2),G*boost(3)+b*rot(3))]
    zero('gauge trace connection cancellation',*((S*T).trace() for T in L))
    f=sp.Symbol('beta')
    C=Matrix(4,6,symbols_real('c0:24'))
    z=Matrix(symbols('y0:6'))
    zero('constraint square',z.adjoint()*(f*C.T*C)*z-f*(C*z).adjoint()*(C*z))
    # Check d/dz of the angular trace of E using A-C=F-G.
    a,m,x,n=symbols_real('a m x n')
    d=1-a
    zero('angular strain',(d+m-x*x*n)/d-(1-x*x*n)/d-(m-a)/d)

def skew():
    from sympy import Function,diff
    z=symbols_real('z0:3')
    h,u,v=[Function(c)(*z) for c in ('h','u','v')]
    M=Matrix(3,3,lambda i,j:Function('T%d%d'%(i,j))(*z));M=M-M.T
    s=0
    for i,j in product(range(3),repeat=2):
        s+=diff(h*u*M[i,j]*diff(v,z[j]),z[i])-h*diff(u,z[i])*M[i,j]*diff(v,z[j])-u*diff(h*M[i,j],z[i])*diff(v,z[j])
    zero('pair divergence on scalar jets',s)
    Y=Matrix(3,3,symbols('z0:9'))
    zero('covariant curl remainder',sum(M[i,j]*(Y[i,j]-(Y[i,j]-Y[j,i])/2) for i,j in product(range(3),repeat=2)))
    for k in range(2,53):
        for r in range(k):
            a=sum(comb(p,r) for p in range(k))
            b=sum((k-1-p)*comb(p,r) for p in range(k))
            c=sum((k+1-p)*comb(p,r) for p in range(k-1))
            if (a,b,c)!=(comb(k,r+1),comb(k,r+2),3*comb(k-1,r+1)+comb(k-1,r+2)):
                raise ArithmeticError((k,r))
    print('PASS exact ordered product and adjacent swap counts through 52')

def spectral():
    s,u,r,a,R,v=symbols('s u r a R v')
    def coord(z):return (z-R*a)/(r*(R-a*z))
    zero('disk coordinates and radial error',coord(R*(a+r*u)/(1+a*r*u))-u,
         coord(s+v)-coord(s)-R*(1-a*a)*v/(r*(R-a*s)*(R-a*(s+v))))
    j,t,p=symbols('j t p')
    zero('centre division and monomial derivative',
         sp.cancel((s**5-p**5)/(s-p))-sum(s**i*p**(4-i) for i in range(5)),
         (s**4).diff(s,2)/2-6*s*s)
    if 10**481*79**4800>=100**4800:raise ArithmeticError('alias decay')
    print('PASS exact geometric alias rate below 1e-481')

# The entries are the complete family checked in the native program. K is
# derivative order. F is the acoustic weight numerator before interpolation.
TABLE=((43,460,0,64,-1,0),(42,0,2800,63,-1,1),(43,410,2770,64,-1,2),
       (33,360,0,64,2000,0),(31,0,2350,64,2000,1),
       (24,270,0,64,4000,0),(22,0,2000,64,4000,1),
       (16,195,0,64,6000,0),(15,0,1650,64,6000,1),
       (7,135,0,64,8000,0),(7,0,1250,64,8000,1),
       (0,0,0,64,8900,1),(0,16,0,64,8450,1),(0,0,100,64,8300,1))
KNOTS=(0,10,25,40,52,68,80,90,100)
SLOPES=((0,-16,-18,-7,0,10,35,80,180),(0,-20,-16,-8,0,12,40,75,140),
        (0,-18,-16,-6,0,12,34,72,160))

def choose(ell,sigma,omega):
    """Minimize the squared entrance scale along the given ray."""
    L2=ell*(ell+1)
    eligible=[]
    for j,(k,l,a,n,t,i) in enumerate(TABLE):
        if sigma*1000<t or L2<l*l or abs(omega)<a:continue
        radial=Rational(l*l,L2) if l else 0
        temporal=Rational(a*a,1)/omega**2 if a else 0
        eligible.append((max(radial,temporal),k,j))
    return min(eligible)[2] if eligible else None

def relative_weight(index,L2,sigma,omega):
    eta=omega**2/(1+L2+sigma**2+omega**2)
    return Rational(TABLE[index][3],64)-eta/512

def log_slope(index,x):
    xx=100*x
    v=SLOPES[TABLE[index][5]]
    for i,(l,r) in enumerate(zip(KNOTS,KNOTS[1:])):
        if xx<=r:return Rational(v[i],10)+(xx-l)*Rational(v[i+1]-v[i],10*(r-l))
    return Rational(v[-1],10)

def linear_piece(index,x_left,w_left,dz):
    """At a knot of proper radius z, return w(z+dz) for 0 <= dz <= 2^-20."""
    return w_left*(1-2*log_slope(index,x_left)*dz)

def sectors():
    L2,sigma,omega,eta=symbols_real('L2 sigma omega eta')
    for j in range(len(TABLE)):
        f=relative_weight(j,L2,sigma,omega)
        if sp.cancel((Rational(TABLE[j][3],64)-f)*512*(1+L2+sigma**2+omega**2)-omega**2)!=0:
            raise ArithmeticError('parameter')
        for k,v in zip(KNOTS,SLOPES[TABLE[j][5]]):
            if log_slope(j,Rational(k,100))!=Rational(v,10):raise ArithmeticError('knot')
        for a,b,u,v in zip(KNOTS,KNOTS[1:],SLOPES[TABLE[j][5]],SLOPES[TABLE[j][5]][1:]):
            if 10*abs(v-u)>100*(b-a) or max(abs(v),abs(u))>180:raise ArithmeticError('Lipschitz')
    step=Rational(1,2**20)
    if not (120+648/(1-36*step))*step<Rational(1,1000):raise ArithmeticError('linearization')
    if not (choose(459,0,0) is None and choose(460,0,0)==0 and choose(0,0,2800)==1
            and choose(410,0,2770)==2 and choose(409,0,2799) is None):
        raise ArithmeticError('sector boundary')
    print('PASS 14 sectors, acoustic weight range and linear interpolation')

if __name__=='__main__':
    waves();harmonics();rotation();centre_obstruction();hodge();gauge();skew();spectral();sectors()
