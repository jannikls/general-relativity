"""Exact first-order reduction, weighted energy identities and indicial checks."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import sympy as sp
from math import comb
from itertools import product
from sympy import symbols,eye,diag,Matrix,sqrt,Rational,zeros
__author__='Jannik Schilling'
def check(label,*values):
    for i,value in enumerate(values):
        for w in list(value) if isinstance(value,sp.MatrixBase) else [value]:
            if sp.expand(w)!=0 and sp.cancel(w)!=0:
                raise ArithmeticError((label,i,sp.factor(w)))
    print('PASS',label)
x,F,G,b,D,M,A,B,Fz,bz=symbols('x F G b D M A B Fz bz')
theta=-1+x*b
r=F+2*G
q=Rational(1,3)
g=1+q
I=range(4)
S=(-1,1,1,1)
E=eye(4)
def unit(i,j):return E[:,i]*E[:,j].T
def boost(i):return unit(i,0)+unit(0,i)
def rot(i):return unit(i,1)-unit(1,i)
K=[0,F,G,G]
Gamma=[b*boost(1)]+[K[i]*boost(i)+b*rot(i) for i in [1,2,3]]
beta=[theta,b,0,0]
def connection():
    # Normalized physical tetrad connection after subtracting the spatial one.
    trace=sum((S[a]*Gamma[a][:,a] for a in I),zeros(4,1))
    check('trace and Lorentz skewness',trace-Matrix([r,-3*b,0,0]),
          *(v.T*diag(*S)+diag(*S)*v for v in Gamma))
    # Angular covariant differentiation rotates both frame slots AND the derivative slot.
    divG=Fz*boost(1)-x*bz*boost(1)
    for i in (2,3):
        m=rot(i)
        divG+=B/x*(m*Gamma[i]-Gamma[i]*m+Gamma[1])
    check('divergence of the boost and skew terms',divG-(Fz-x*bz+2*B*(F-G)/x)*boost(1))
    # Expand the contracted normalized second derivative. Noncommutative
    # symbols keep connection products ordered.
    t=sp.symbols('T0:4',commutative=False)
    y=sp.symbols('y0:4',commutative=False)
    f=sp.Symbol('field',commutative=False)
    for p in (0,1):
        U=[t[i]+p*beta[i] for i in I]
        lower=sum(S[i]*((2*U[i]-beta[i])*y[i]+(U[i]-beta[i])*U[i]*f)
                  -trace[i]*(y[i]+U[i]*f) for i in I)
        normal=(theta-r-2*U[0])*y[0]+sum(2*(U[i]+beta[i])*y[i] for i in (1,2,3))
        normal+=(sum(S[i]*U[i]**2 for i in I)+(theta-r)*U[0]+2*b*U[1])*f
        check('wave coefficients p='+str(p),lower-normal)
def tensor(name):
    h=zeros(4)
    for j in I:
        for i in range(j+1):h[i,j]=h[j,i]=sp.Symbol(name+str(i)+str(j))
    return h
def matter():
    h=tensor('h')
    V=tensor('V')
    P=[V]+[tensor('P'+str(i)) for i in range(1,4)]
    v=Matrix([0,*symbols('v1:4')])
    cov=Matrix([-1,0,0,0])
    du=v+h[0,0]*E[:,0]/2
    dcov=diag(*S)*du+h[:,0]
    rho=sp.Symbol('density')
    delta=g*(cov*dcov.T+dcov*cov.T)+q*h+diag(1,q,q,q)*g*rho/sqrt(q)
    target=diag(*[g*rho*c/sqrt(q) for c in (1,q,q,q)])+q*h
    target[0,0]-=g*h[0,0]
    for i in range(1,4):target[i,0]=target[0,i]=-h[0,i]-g*v[i]
    check('normalization and stress',h[0,0]-2*du[0],target-delta)
    nabla=[p-c.T*h-h*c for p,c in zip(P,Gamma)]
    vel=Matrix([0,*symbols('dv1:4')])
    dlog=[-r,-3*b,0,0]
    # Euler energy, including the variation of the volume density.
    div=sum((Gamma[i]*du)[i] for i in I)+V[0,0]/2
    energy=div+sum(S[i]*V[i,i]/2+dlog[i]*du[i] for i in I)
    check('energy derivative source',energy-sum(V[i,i] for i in (1,2,3))/2)
    momentum=[]
    for i in (1,2,3):
        acc=vel[i]+sum((Gamma[a][i,0]+Gamma[0][i,a])*du[a] for a in I)
        acc+=nabla[0][0,i]-nabla[i][0,0]/2
        proj=q*sum((-S[a]*h[i,a]+int(a==0)*du[i])*dlog[a] for a in I)
        momentum.append(acc+proj-vel[i]-(K[i]-q*r)*(v[i]+h[i,0])-V[0,i]+P[i][0,0]/2)
    check('three Euler momentum rows',*momentum)
    R=zeros(4)
    for i,j in product(I,I):
        if i>=j:continue
        R[i,j]=R[j,i]=((g*D-2*M if j==1 else M+q*D) if not i else (D-M if i==1 else 2*M))
    def curvature(i,a,j,c):
        return R[i,a]*(int(i==j and a==c)-int(i==c and a==j))
    check('Ricci contraction',*(sum(S[a]*curvature(i,a,i,a) for a in I)-2*D*(1 if i==0 else q) for i in I))
    check('two-index Riemann action',*(sum(curvature(i,a,j,c)*S[a]*S[c]*h[a,c] for a,c in product(I,I))
        +S[i]*S[j]*R[i,j]*h[i,j]-int(i==j)*sum(R[i,a]*h[a,a] for a in I) for i,j in product(I,I)))
def current():
    # Transpose variables are independent. Substitute conjugates only on the real slice.
    n=4
    def col(c):return Matrix(symbols(c+'0:4'))
    u,v,du,dv=map(col,['u','v','du','dv'])
    s,t,w,l,div,qinv=symbols('s t w slope div qinv')
    T=Matrix(n,n,symbols('m0:16'))
    R=Matrix(n,n,symbols('r0:16'))
    X=x*eye(n)+T+T.T
    eq=(v.T*(s*u+X*du-R*u)+((t*v+X*dv-R*v).T)*u)[0]*w
    flux=w*(dv.T*X*u+v.T*X*du+v.T*(div*eye(n)+l*X)*u)[0]
    bulk=w*(v.T*((s+t-div)*eye(n)-l*X-R-R.T)*u)[0]
    check('Hermitian divergence and inverse-degree scaling',eq-flux-bulk,qinv*eq-qinv*flux-qinv*bulk)
    check('two radial weights',*((bulk.subs(l,-2*c*x)-w*(v.T*((s+t-div+2*c*x*x)*eye(n)
                      +2*c*x*(T+T.T)-R-R.T)*u)[0]) for c in (3,6)))
    z=sp.Symbol('speed')
    # One wave polarization and its three derivatives, one pressure and three velocities.
    H=diag(*([x]*8))
    H[0,1]=H[1,0]=-1
    H[4,5]=H[5,4]=sqrt(q)
    check('two characteristic speeds',(z*eye(8)-H).det()-(z-x)**4*((z-x)**2-1)*((z-x)**2-q))
    principal=[]
    for i in (1,2,3):
        Z=unit(0,i)+unit(i,0)
        principal.append(int(i==1)*x*E-Z)
    gram=sum((p*p.T for p in principal),zeros(4))
    check('full gradient Gram matrix',gram-(1+x**2)*E-2*unit(0,0)+2*x*boost(1))
    for j in range(70):
        a=sum(comb(69-k,j) for k in range(70))
        c=sum(k*comb(69-k,j) for k in range(70))
        if a!=comb(70,j+1) or c!=comb(70,j+2):raise ArithmeticError(j)
    print('PASS ordered commutation multiplicities to 70')
def endpoints():
    # Centre inverses used for all 14 radiative degrees and for the dipole.
    l,k,s,n,d=symbols('ell k lambda n d')
    a=Matrix([[-l,d],[l*(l+1)/d,-l-1]])/2
    c=Matrix([[-l-2,d],[(l+2)*(l-1)/d,1-l]])/2
    Z=diag(a,c,zeros(1))
    Z[4,:]=Matrix([[-n,0,0,-d/2,-(l-1)/2-s]])
    U=Matrix([[1,0],[l/d,0],[-2*n/(l+2),(1-l-2*s)/(l+2)],[-2*n/d,(1-l-2*s)/d],[0,1]])
    check('centre data and both shifted inverses',Z*U,
          *((k*eye(2)-h).det()-k*(k+l+Rational(1,2)) for h in (a,c)))
    T=zeros(5)
    T[1,:]=Matrix([symbols('r0:5')])
    Y=T.trace()*eye(5)-T.T
    check('rank one residue and exterior inverse',*(v*v-T.trace()*v for v in (T,Y)),
          *((k*eye(5)-v)*(eye(5)+v/(k-T.trace()))-k*eye(5) for v in (T,Y)))
    # These are the physical velocities in the normalized chart, not orbital degrees.
    ell=symbols('ell',positive=True)
    t,a,h,n,m,l,H0,da,dN=symbols('t a h n m l H0 da dN')
    sys.path.insert(0,str(Path(__file__).resolve().parent/'.'))
    from scaled import equations
    col=symbols('u0:5');dc=symbols('r0:5')
    eq=Matrix(equations(ell,q,s,t,a,h,n,m,l,H0,da,dN,*col,
            *[df+((s+i)*l-s)*f for i,f,df in zip((ell,ell,ell+2,ell+2,ell+1),col,dc)]))
    check('GMG derivative pivots',eq.jacobian(dc).det()-(1-t)*(1-t/3))
    if max(sp.degree(row,s) for row in eq)!=2:raise ArithmeticError('frequency degree')
    print('PASS GMG frequency degree 2')
if __name__=='__main__':
    connection();matter();current();endpoints()
