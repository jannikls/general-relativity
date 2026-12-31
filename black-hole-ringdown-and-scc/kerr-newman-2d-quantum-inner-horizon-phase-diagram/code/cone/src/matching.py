"""Exact independent matching from the first-order phantom-gauge equations.
Construct a fundamental matrix, integrate the drive by variation of constants,
solve throat polynomials, sum angular products from Wigner factorials."""
import sympy as S
from sympy import Matrix as M, Rational as Q, diff, cancel, factor, sqrt, factorial as fac

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

r,z,u,t=S.symbols('r z u t', real=True)
p=r-1
def check(e):
    if isinstance(e,S.MatrixBase):
        for v in e:check(v)
    else:
        v=cancel(e)
        require(v==0,v)
def at(F,b):return F.applyfunc(lambda x:S.limit(x,r,b))
def fact(F):return F.applyfunc(factor)
# rho^2 B' contains (6-4/r)K, K' contains +2 B/r.
D=M([[3/r,2/r],[(6-4/r)/p**2,2/p-3/r]])
def basis(mat,den,degree):
    # Polynomial kernel over Q, operated on simultaneously for all components.
    k=mat.rows
    row=M([[r**j/den for j in range(degree+1)]])
    L=S.diag(*([row]*k))
    R=(L.diff(r)-mat*L).applyfunc(lambda v:cancel(v*den*p**2*r))
    rows=[]
    for i in range(k):
        coeff=[S.Poly(v,r,domain=S.QQ) for v in R.row(i)]
        rows.extend([[v.nth(j) for v in coeff] for j in range(degree+4)])
    V=M.hstack(*M(rows).nullspace())
    require(V.cols==k)
    Y=fact(L*V)
    check(Y.diff(r)-mat*Y)
    return Y
Y=basis(D,r*p**2,6)
Y=fact(Y*M.vstack(at(p*Y.row(0),1),at(Y.row(0)/r**3,S.oo)).inv())
K,B=Y.col(1)
print('dipole fundamental',Y,'Wronskian',factor(Y.det()))
check(K-p**4/r);check(B-2*p**3/r);check(Y.det()-5*p**2/2)
# In the (A,K,B,Z) ordering. Split the sources by computing the linear
# terms of the KN rational factors. u denotes i*a times a cosine matrix entry.
def lin(expr):return cancel(diff(expr,u).subs(u,0))
R=1/(r-u);T=1/(r+u)
drive=M([-6*B/r,lin(3*R*K+(4*r*R**2-2*R)*B),
         lin((6-8*T+4*r*T**2)*K/p**2-3*R*B),6*K/(r*p**2)])
L=M([[3/r,0,2,6-8/r],[0,3/r,2/r,-2],
     [2/p**2,(6-4/r)/p**2,2/p-3/r,0],[1/r/p**2,-2/p**2,0,2/p-3/r]])
Y=basis(L,r*p**3,8)
# Normalize first two columns by A's Laurent coefficients of orders -2 and 0.
n0=at(p**2*Y.row(0),1)
n1=at((p**2*Y.row(0)).applyfunc(cancel).diff(r,2)/2,1)
ninf=at(Y[:2,:]/r**4,S.oo)
H=fact(Y*M.vstack(n0,n1,ninf).inv())
print('quadrupole columns')
for col in H.columnspace():print(list(col))
check(H.diff(r)-L*H)
check(H.det()-35*p**4/16)
print('Wronskian',factor(H.det()),'drive',list(fact(drive)))
Z=(H.inv()*drive).applyfunc(cancel)
v=Z.applyfunc(lambda x:S.integrate(x,r))
v=fact(v-M([S.limit(v[i],r,1 if i<2 else S.oo) for i in range(4)]))
print('variation primitives',list(v))
P=fact(H*v)
check(P.diff(r)-L*P-drive)
print('response',list(P))
check(P-M([0,p**4/r**2,2*p**2/r**2,2*p**2/r]))
check(at(P/r**4,S.oo))
beta=at(H[2:4,2:4]/p**2,1);amp=at(P[2:4,:]/p**2,1)
print('B,Z regular map',beta,'response',amp)
check(beta-M([[1,-1],[1,-1]])/2);check(amp-M([2,2]))
# Leading throat equations. u=i*x is an indeterminate. Solve, do not seed
# either horizon value. Common ingoing phase has been extracted.
def ode(f):return (z**2-1)*diff(f,z)-2*(z+u)*f
def solve(eqs,co):
    lin=[a for f in eqs for a in S.Poly(f,z).all_coeffs()]
    out=S.solve(lin,co,dict=True);require(len(out)==1 and len(out[0])==len(co))
    return out[0]
h=S.symbols('h:4');k=z**4+sum(h[i]*z**i for i in range(4))
k=S.expand(k.subs(solve([ode(diff(k,z))-4*k],h)))
b=diff(k,z)/2
check(ode(b)-2*k)
print('throat K dipole',k,'inner',factor(k.subs(z,-1)),'outer',factor(k.subs(z,1)))
h=S.symbols('h:4');a0,k0=h[:2];b0=z*z+h[2]*z+h[3]
s=solve([ode(b0)-2*a0-2*k0,ode(b0)-a0+2*k0],h)
a0,k0,b0=[factor(e.subs(s)) for e in [a0,k0,b0]]
print('throat A,K,B=Z quadrupole',a0,k0,b0)
check(a0+4*k0);check(k0+Q(2,3)*u*(1-u**2));check(k.subs(z,-1)-(2+u)*k0)
check((k.subs(z,-1)*k.subs({z:-1,u:-u}))-(k.subs(z,1)*k.subs({z:1,u:-u})))
C=M([[2,-2],[2,-2]]);E=M([[2,2],[1,-2]])
print('near indicial eigenvalues',list((C*E).eigenvals()))
# Wave-zone U=r^3 f, f=r g(2 i omega r). Kummer M(1,6,t) in closed form.
g=120*(S.exp(t)-sum(t**i/fac(i) for i in range(5)))/t**5
check(t*diff(g,t,2)+(6-t)*diff(g,t)-g)
check(S.limit(g,t,0)-1);check(S.limit(t*g,t,-S.oo)+5)
norm=(1+(a0/k0)**2/4)
diagonal=norm*Q(2,5)**2*(4*beta[0,0]**2+beta[0,1]**2)
check(diagonal-1)
print('quadrupole diagonal weight after matching',diagonal)
# Weyl field. f_z = d*u_rad, lambda_D=1. f is regular at z=1.
f=(z-2*u)/(1-2*u)
check((z*z-1)*diff(f,z,2)+(z-2*u)*diff(f,z)-f)
w=(S.exp(t)-1)/t
# Far regular f_wave = r g(t), t=2 i omega r. t g''+(3-t)g'-g=0.
g=2*(S.exp(t)-1-t)/t**2
check(t*diff(g,t,2)+(3-t)*diff(g,t)-g)
check(S.limit(g,t,0)-1);check(S.limit(t*g,t,-S.oo)+2)
check(f.subs(z,-1)*f.subs({z:-1,u:-u})-1)
print('Weyl throat',f,'wave coefficient',S.limit(t*g,t,-S.oo))
# Wigner d_{m,-s} from ladder factorials with t=tan(theta/2), normalized
# so the full angular average of |h|^2 is 1. No angular table supplied.
def h(l,m,s):
    j=-s
    n=sqrt((2*l+1)*fac(l+j)*fac(l-j)*fac(l+m)*fac(l-m))
    return (-1)**s*n*sum((-1)**(m-j+k)*t**(m-j+2*k)/
        (fac(l+j-k)*fac(k)*fac(m-j+k)*fac(l-m-k))
        for k in range(max(0,j-m),min(l+j,l-m)+1))/(1+t*t)**l
def even(y):return factor((y+y.subs(t,1/t))/2)
c=(1-t*t)/(1+t*t);sin=2*t/(1+t*t);P2=(3*c*c-1)/2
def mean(y):return S.integrate(cancel(y*2*t/(1+t*t)**2),(t,0,S.oo))
for m in range(-2,3):
    H1=h(2,m,1);H2=h(2,m,2)
    for y in [H1,H2]:check(mean(y*y)-1)
    mix=even((4*H2**2+H1**2)/5)
    check(mix-1-[-1,-Q(1,2),1][abs(m)]*P2)
    if abs(m)<2:
        L1=h(1,m,1)
        check(even(L1*L1)-1-[-1,Q(1,2)][abs(m)]*P2)
        xi=mean(c*L1*H1)
        check(mean(sin*L1*H2)-2*xi)
        check(xi**2-Q(4-m*m,20))
        check(4*xi*even(L1*H1)+3*m*P2)
        weight=cancel(Q(4,9)*norm*(amp[0]*xi)**2)
        check(weight-Q(4,9)*(4-m*m))
        print('m',m,'xi',xi,'sin projection',2*xi,'cross/P2',-3*m,'mixing weight',weight)
# Full IWP twist, including the a*epsilon^2 term.
e,a=S.symbols('epsilon a')
U=1+1/r+e*r*z;V=a*(e/r-z/r**2)
W=a*(1-z*z)*(2/r+1/r**2+2*e*z-2*e**2*r)
for X in [U,V]:check(diff(r*r*diff(X,r),r)+diff((1-z*z)*diff(X,z),z))
check(diff(W,z)+2*r*r*(U*diff(V,r)-V*diff(U,r)))
check(diff(W,r)-2*(1-z*z)*(U*diff(V,z)-V*diff(U,z)))
print('omitting nonlinear twist term leaves radial residual',2*a*e**2*(1-z*z))
print('PASS exact matching')
