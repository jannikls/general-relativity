"""Exact reductions. No numerical solution enters these tests."""
if not __debug__:raise RuntimeError('Assertions required')
import sympy as s
from disc import c,disc,g
from disc import s as v0
k=c*c
target=((5*k+1)**2*v0**2+c*(12*k**3-6*k**2+16*k+2)*v0+k*(3*k-1)**2)/g**2
assert s.factor(disc-target)==0
v,Z,L,J,H,w,A,z,b,u,x=s.symbols('v Z L J H w A z b u x')
R,P,U,V=s.symbols('R P U V') # D ln w, D rapidity, time parts
rhoD=R-2*L-2
rhoT=R+U-2*J
en=Z*rhoT+v*rhoD+g*(v*Z*(P+V)+P+Z*J+v*(H+2))
mo=g*(Z*(P+V)+v*P+H+v*Z*J)+k*(v*Z*rhoT+rhoD)
for a in [c,-c]:
    d=Z*(1+a*v)+v+a
    f=-(1+a*v)*H-(v+a)*Z*J-2*a*v+2*a/g*(d*L+v+a)-Z*(1+a*v)*(V+a/g*(U-2*(J-L)))
    assert s.cancel((mo+a*en)/g-d*(P+a/g*R)+f)==0
assert s.factor(s.Matrix([en,mo]).jacobian([R,P]).det()-g*((Z+v)**2-k*(1+Z*v)**2))==0
print('Fluid characteristics, sonic compatibility and slope discriminant verified')
# static radial Euler and Einstein equations
r,p,rho,m,N,A,C,F,om=s.symbols('r p rho m N A C F omega2')
h=rho+p
pi=s.pi
l=A*(4*pi*r*rho-m/r**2)
n=A*(m/r**2+4*pi*r*p)
cp,rp=s.symbols('Cp rhop')
Z,Y,W=s.symbols('zeta zetap zetapp')
def dr(q):
    rules={r:1,p:-h*N,rho:rp,m:4*pi*r*r*rho,A:2*l*A,C:cp,F:(N-2/r)*F,Z:Y,Y:W,
           N:2*l*N+A*(4*pi*h-2*m/r**3-4*pi*r*h*N)}
    return sum(s.diff(q,a)*b for a,b in rules.items())
# A = exp(2 Lambda), F=exp(nu)/r^2, N=nu'
xi=F*Z
dm=-4*pi*r*r*h*xi
dp=F*(-C*Y+h*N*Z)
de=dr(dm)/(4*pi*r*r)
assert s.cancel(de+F*(h*Y+rp*Z))==0
dn=4*pi*r*A*dp+A/r**2*(1+2*r*N)*dm
euler=dr(dp)+(dp+de)*N+h*dn-om*h*A/(F*r*r)**2*xi
sl=C*W+(cp+C*(l+3*N-2/r))*Y+h*(N*N+4*N/r-8*pi*A*p+om*A/(F*r*r)**2)*Z
assert s.cancel((euler/F+sl).subs(N,n))==0
a,t=s.symbols('a t',positive=True)
assert s.simplify(s.diff(t**(a+1)*s.diff(t**Z,t),t)/t**(a+Z-1)-Z*(Z+a))==0
assert s.simplify(s.diff(t**(-2)*s.diff(t**Z,t),t)/t**(Z-4)-Z*(Z-3))==0
print('Pulsation reduction, constraints, centre and vacuum indicial polynomials verified')
# Local kink slope equation, using the sign of the signed discriminant
from disc import q
theta=s.Symbol('theta')
a,b,e=q.all_coeffs()
assert s.cancel(s.diff(q.as_expr(),q.gens[0]).subs(q.gens[0],(-b-theta)/(2*a))+theta)==0
# l=2 transport exponents from circulation at the centre
j=s.Symbol('j',integer=True,nonnegative=True)
power=1-2*k/g-(3+2*j)*(1-2/(3*g))
assert s.simplify(power.subs(c,1/s.sqrt(3))+1+j)==0
print("Signed splitting and central axial circulation indices verified")

# Check the change of independent variable including the acoustic factor.
for d in (1,2):
    z,c=s.symbols('z c',positive=True)
    rho=z**(2*d-1)
    p=rho*z**d
    cs2=p.diff(z)/rho.diff(z)
    dh=p.diff(z)/(rho+p)
    assert s.cancel(dh-(3*d-1)*z**(d-1)/(1+z**d))==0
    assert s.cancel(z*dh/cs2-(2*d-1)/(1+z**d))==0
    assert 2*(3*d-1)==d*(6-2//d)
print('TOV enthalpy, redshift and Cowling surface factors verified')
