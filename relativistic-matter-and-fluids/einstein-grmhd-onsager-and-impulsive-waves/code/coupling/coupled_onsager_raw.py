"""Four-dimensional symbolic checks, including timelike data and null jump jets."""
import sys
sys.dont_write_bytecode=True
import sympy as s
from itertools import product
import tensors as kit

I=range(4)
eta=s.diag(-1,1,1,1)
count=0
def check(expr):
    global count
    for z in (list(expr) if isinstance(expr,s.MatrixBase) else [expr]):
        if z!=0 and s.cancel(s.expand(z))!=0 and s.simplify(z)!=0:
            raise ArithmeticError(s.simplify(z))
        count+=1

def laws():
    n,e,p,S,h,T,dn,dS,dp=s.symbols('n e p S h T dn dS dp',nonzero=True)
    u=s.Matrix([1,0,0,0])
    B=s.Matrix([0,*s.symbols('B1:4')])
    du=s.Matrix([0,*s.symbols('w1:4')])
    dB=s.Matrix([B.dot(du),*s.symbols('dB1:4')])
    check(u.dot(eta*dB)+B.dot(eta*du))
    eps=s.Symbol('eps')
    def flux(u,B,n,e,p,S):
        m=B.dot(eta*B)
        stress=(e+p+m)*u*u.T+(p+m/2)*eta-B*B.T
        ind=u*B.T-B*u.T
        return (n*u).row_join(stress).row_join(ind), n*S*u
    F,Q=flux(u+eps*du,B+eps*dB,n+eps*dn,e+eps*(h*dn+n*T*dS),p+eps*dp,S+eps*dS)
    V=s.Matrix([h/T-S,*(eta*u/T),*(eta*B/T)])
    check((F.diff(eps)*V+Q.diff(eps)).subs({eps:0,e:n*h-p}))
    # Tangential coordinate changes generate arbitrary metric jets at an orthonormal point.
    G=lambda a,i,j:s.Symbol(f'G{a}{min(i,j)}{max(i,j)}')
    L=[s.Matrix(4,4,lambda a,j:G(a,i,j)) for i in I]
    dg=[A.T*eta+eta*A for A in L]
    for a,i,j in product(I,repeat=3):
        check(sum(eta[a,k]*(dg[i][k,j]+dg[j][k,i]-dg[k][i,j])/2 for k in I)-G(a,i,j))
    U=s.Matrix(s.symbols('u0:4'))
    for X in [U,s.Matrix(4,4,lambda i,j:s.Symbol(f't{min(i,j)}{max(i,j)}')),
              s.Matrix(4,4,lambda i,j:s.sign(i-j)*s.Symbol(f'f{min(i,j)}{max(i,j)}'))]:
        for j in range(X.cols):
            div=sum((A.trace()*X-A*X-(X*A.T if X.cols==4 else s.zeros(4,1)))[i,j]
                    for i,A in enumerate(L))
            src=sum(G(j,i,k)*X[i,k] for i,k in product(I,repeat=2)) if X.cols==4 else 0
            check(div+src)
    # ADM density in independent lapse, shift and symmetric 3-metric.
    N=s.Symbol('N',positive=True)
    w=s.Matrix(s.symbols('w0:3'))
    H=s.Matrix(3,3,lambda i,j:s.Symbol(f'h{min(i,j)}{max(i,j)}'))
    P=s.eye(4); P[1:,0]=w
    g=P.T*s.diag(-N**2,H)*P
    check(g.det()+N**2*H.det())
    check(g*s.Matrix([1,*(-w)])/N-s.Matrix([-N,0,0,0]))
    # Pointwise projection, including the derivative of the moving basis.
    for j in I:
        X=s.Matrix(s.symbols('X0:4'))
        dX=s.Matrix(s.symbols('dX0:4'))
        M=s.Matrix(4,4,lambda a,b:s.Symbol(f'M{a}{b}'))
        dM=s.Matrix(4,4,lambda a,b:s.Symbol(f'dM{a}{b}'))
        check(((M+eps*dM)*(X+eps*dX)).diff(eps).subs(eps,0)[j]-(M*dX+dM*X)[j])
    # Exact finite-scale cancellation for all flux slots.
    V,R,dV,dF,C,Ru,Vg=s.symbols('V R dV dF C Ru Vg')
    lhs=-V*(C-dF)-dV*R-V*dF # dF denotes divergence of R
    check(lhs+(dV-Vg)*Ru+(dV-Vg)*(R-Ru)+Vg*R+V*C)

def gauges():
    # Harmonic principal part: linearize Ricci at eta, arbitrary covector and metric amplitude.
    k=s.Matrix(s.symbols('k0:4'))
    A=s.Matrix(4,4,lambda i,j:s.Symbol(f'a{min(i,j)}{max(i,j)}'))
    H=A*eta*k-k*(eta*A).trace()/2
    def dgamma(a,i,j):
        return eta[a,a]*(k[i]*A[a,j]+k[j]*A[a,i]-k[a]*A[i,j])/2
    Ric=s.Matrix(4,4,lambda i,j:sum(k[a]*dgamma(a,i,j)-k[j]*dgamma(a,i,a) for a in I))
    check(2*Ric+k.dot(eta*k)*A-k*H.T-H*k.T)
    # ADM at an adapted event N=1, shift=0, spatial metric=I, first jets arbitrary.
    # Do not set their derivatives to zero. Stress includes an arbitrary magnetic part.
    dN=s.symbols('l0:4')
    dw=[s.Matrix([s.Symbol(f's{i}{j}') for j in range(3)]) for i in I]
    dh=[s.Matrix(3,3,lambda j,k:s.Symbol(f'h{i}{min(j,k)}{max(j,k)}')) for i in I]
    dg=[]
    for i in I:
        g=s.diag(-2*dN[i],dh[i])
        g[0,1:]=dw[i].T; g[1:,0]=dw[i]
        dg.append(g)
    def G(a,i,j):
        return eta[a,a]*(dg[i][a,j]+dg[j][a,i]-dg[a][i,j])/2
    T=s.Matrix(4,4,lambda i,j:s.Symbol(f'T{min(i,j)}{max(i,j)}'))
    C=s.Matrix([-sum(G(a,i,j)*T[i,j] for i,j in product(I,repeat=2)) for a in I])
    K=s.Matrix(3,3,lambda i,j:(dw[i+1][j]+dw[j+1][i]-dh[0][i,j])/2)
    energy=C[0]+sum(dN[i]*T[i,0] for i in I)
    check(energy-sum(K[i,j]*T[i+1,j+1] for i,j in product(range(3),repeat=2))
          +sum(T[i,0]*dN[i] for i in range(1,4)))
    for a in range(1,4):
        mom=C[a]+sum(dg[i][a,j]*T[i,j] for i,j in product(I,repeat=2))
        check(mom-sum(dg[a][i,j]*T[i,j]/2 for i,j in product(I,repeat=2)))
    # Exact increment powers under independent g and U increments.
    u,g=s.symbols('u g')
    check((u+g)**3-u**3-3*u*u*g-3*u*g*g-g**3)
    # Resonant wave response to a null source (zero displacement and velocity).
    t,x,r=s.symbols('t x r',real=True,nonzero=True)
    y=t*s.sin(r*(t-x))/(2*r)+s.sin(r*t)*s.sin(r*x)/(2*r**2)
    check(y.subs(t,0)); check(y.diff(t).subs(t,0))
    check(y.diff(t,2)-y.diff(x,2)-s.cos(r*(t-x)))

def planes():
    t,x,y,z=X=s.symbols('t x y z')
    a,b,c,Y,p,n=[s.Function(f)(t,x) for f in ('a','b','c','Y','p','n')]
    E=s.exp(2*a)
    g=s.diag(-E,E,s.exp(2*b+2*c),s.exp(2*b-2*c))
    R=kit.riemann(g,X)
    ric=s.Matrix(4,4,lambda i,j:sum(R[k,i,k,j] for k in I))
    G=ric-g*(g.inv()*ric).trace()/2
    dt=lambda f:f.diff(t)
    dx=lambda f:f.diff(x)
    box=lambda f:dx(dx(f))-dt(dt(f))
    dot=lambda f,h:dx(f)*dx(h)-dt(f)*dt(h)
    H=2*(dt(a)*dt(b)+dx(a)*dx(b))-dt(c)**2-dx(c)**2
    xx=-2*dt(dt(b))+H+dx(b)**2-3*dt(b)**2
    tx=-2*dx(dt(b))+2*(dx(a)*dt(b)+dt(a)*dx(b)-dt(b)*dx(b)-dt(c)*dx(c))
    expected=s.diag(xx-2*box(b)-4*dot(b,b),xx,*[
        g[i,i]/E*(box(a+b+j*c)+dot(b+j*c,b+j*c)) for i,j in [(2,-1),(3,1)]])
    expected[0,1]=expected[1,0]=tx
    check(G-expected)
    l,k=s.symbols('lambda k')
    # Extract the delta coefficient for [a_u]=k, [c_u]=2 lambda, [b_u]=0.
    du=[1,-1,0,0]
    def delta(f):
        return sum(s.expand(f).coeff(h.diff(X[i],X[j]))*du[i]*du[j]*w
                   for h,w in ((a,k),(c,2*l)) for i,j in [(0,0),(0,1),(1,1)])
    check(G.applyfunc(delta))
    for i,sgn in [(2,-1),(3,1)]:
        check(delta(R[i,0,i,0])-sgn*2*l)
    # Check the Rosen curvature obstruction directly on a null-coordinate metric.
    f=s.Function('f')(t)
    Rosen=s.diag(0,0,s.exp(2*f),s.exp(-2*f))
    Rosen[0,1]=Rosen[1,0]=-s.Rational(1,2)
    check(kit.ricci(Rosen,X)+s.diag(2*dt(f)**2,0,0,0))
    # Use exp(Y) instead of hyperbolic functions to retain exact rational arithmetic.
    ch=(s.exp(Y)+s.exp(-Y))/2
    sh=(s.exp(Y)-s.exp(-Y))/2
    U=s.exp(-a)*s.Matrix([ch,sh,0,0])
    W=s.exp(-a)*s.Matrix([sh,ch,0,0])
    L=s.Symbol('L')
    B=L*s.exp(-2*b)*W
    mag=L**2*s.exp(-4*b)/2
    J=s.exp(2*a+2*b)
    T=(4*p+2*mag)*U*U.T+(p+mag)*g.inv()-B*B.T
    T=T.applyfunc(lambda f:s.expand(f))
    F=U*B.T-B*U.T
    check((J*F).applyfunc(s.expand)-s.Matrix([[0,L,0,0],[-L,0,0,0],[0]*4,[0]*4]))
    low=g*T*g
    check(low[0,0]-low[1,1]-2*E*(p+mag))
    for i in (2,3): check(low[i,i]-g[i,i]*(p+mag))
    gamma=kit.christoffel(g,X)
    div=s.Matrix([sum((J*T[i,j]).diff(X[i])/J+sum(gamma[j,i,m]*T[i,m] for m in I) for i in I) for j in I])
    D=lambda f:ch*dt(f)+sh*dx(f)
    N=lambda f:sh*dt(f)+ch*dx(f)
    r1=3*D(p)+4*p*(N(Y)+D(a+2*b))
    r2=4*p*(D(Y)+N(a))+N(p)
    check(-s.exp(a)*U.dot(g*div)-r1)
    check(s.exp(a)*W.dot(g*div)-r2)
    mass=sum((J*n*U[i]).diff(X[i])/J for i in I)
    check(D(3*s.log(p)-4*s.log(n))-r1/p+4*s.exp(a)*mass/n)
    for sign in (-1,1):
        cs=sign/s.sqrt(3)
        f=Y+3*cs*s.log(p)/4
        check(D(f)+cs*N(f)+N(a)+cs*D(a+2*b)-(r2+cs*r1)/(4*p))
    # Null components of the residual left after evolution.
    d,f=[s.Function(j)(t,x) for j in ('d','f')]
    residual=s.zeros(4); residual[:2,:2]=s.Matrix([[d,f],[f,d]])
    mixed=g.inv()*residual
    for j in I:
        check(sum(sum(gamma[m,i,j]*mixed[i,m] for m in I) for i in I))
    # Constraint transport: J times the mixed base residual has flat divergence.
    current=(J*mixed).applyfunc(s.simplify)
    div0=dt(current[0,0])+dx(current[1,0])
    div1=dt(current[0,1])+dx(current[1,1])
    for sign in (-1,1):
        field=s.exp(2*b)*(d+sign*f)
        check(div0+sign*div1+dt(field)-sign*dx(field))
    # Diagonalize the transverse equations, keeping magnetic pressure.
    by=E*G[2,2]/g[2,2]-E*(p+mag)
    bz=E*G[3,3]/g[3,3]-E*(p+mag)
    check((bz-by)/2-box(c)-2*dot(b,c))
    check((bz+by)/2-box(a+b)-dot(b,b)-dot(c,c)+E*(p+mag))
    check((G[0,0]-G[1,1]-low[0,0]+low[1,1])/(-2)-box(b)-2*dot(b,b)-E*(p+mag))
    # Timelike constraints at x=0, for either trace of c_t.
    h,P=s.symbols('h P')
    K=(P-L**2/2+2*l**2-h**2)/(2*h)
    for sign in (-1,1):
        jets={dt(dt(b)):0,dx(dt(b)):l**2+s.Rational(1,2),dt(b):0,dx(b):h,
              dx(a):K,dt(a):0,dt(c):sign*l,dx(c):-sign*l}
        check(xx.xreplace(jets)-P+L**2/2)
        check(tx.xreplace(jets)+1)

def shock():
    v,w,L=s.symbols('v w L',positive=True)
    p=(1-v**2)/(4*v)
    n=s.sqrt(1-v**2)/v
    gamma=1/s.sqrt(1-v**2)
    U=gamma*s.Matrix([1,v,0,0])
    B=L*gamma*s.Matrix([v,1,0,0])
    stress=(4*p+L**2)*U*U.T+(p+L**2/2)*eta-B*B.T
    H=U*B.T-B*U.T
    flux=(n*U).row_join(stress).row_join(H)[1,:]
    P=(1+3*v**2)/(4*v)
    check(flux-s.Matrix([[1,1,P-L**2/2,0,0,-L,0,0,0]]))
    check(flux.subs(v,w)-flux.subs(v,1/(3*w)))
    check(p**3/n**4-v*(1-v**2)/64)
    check((v*(1-v**2)).subs(v,1/(3*w))-w*(1-w**2)-(3*w**2-1)**3/(27*w**3))
    check((1/p).diff(v)*(P-P.subs(v,w))-
          (3*s.log(p)-4*s.log(n)+(P-P.subs(v,w))/p).diff(v))
    check(P-P.subs(v,w)-3*(v-w)*(v-1/(3*w))/(4*v))

if __name__=='__main__':
    for fn in (laws,gauges,planes,shock):
        fn()
        print(fn.__name__,count,'cumulative identities')
