"""Small independent symbolic and ball checks for the band estimate and the news interval."""
import sympy as sp
from flint import arb as R,ctx
ctx.prec=180
x,v,l=sp.symbols('x v l',real=True)
def lap(f):
    return sp.diff((1-x*x)*sp.diff(f,x),x)
s=1-v*x
f=s*sp.log(s)
rho=(1-v*v)**2/s**3
assert sp.simplify(lap(lap(f)+2*f)-2*(rho-1-3*v*x))==0
for j,y in enumerate([1,v]):
    assert sp.simplify(sp.integrate(x**j*rho,x).subs(x,1)-sp.integrate(x**j*rho,x).subs(x,-1)-2*y)==0
P=(1-v*v)/s**2
assert sp.simplify(lap(sp.log(s))-(P-1))==0
y=(1-v*v)/s
assert sp.simplify(lap(P)/P-(8*y-6*y*y-2*(1-v*v))/(1-v*v))==0
W=(l-1)*l*(l+1)*(l+2)
assert sp.simplify((2*l+1)/W-(1/((l-1)*l)-1/((l+1)*(l+2)))/2)==0
# External TT number and shear projection use the same coefficient.
assert 32*sp.pi/4/(2*(2*sp.pi)**3)==1/(2*sp.pi**2)
assert sp.simplify((16*sp.pi)**2*2/(32*sp.pi**2))==16
print('PASS occupation 16, Coulomb inversion, mass, dipole, harmonic telescope, photon identities')
d=sp.symbols('d',positive=True)
Q=sp.integrate(2*sp.pi*(1-x*x)**2*(2/d**2)**2,(x,1-d,1))
assert sp.simplify(Q-8*sp.pi*(3*d*d-15*d+20)/(15*d))==0
print('PASS signed cap cost',sp.factor(Q))
# Integrate the uniform logarithmic energy. With theta and phi the inverse cosines,
# the sine-series coefficient of a uniform coordinate is pi/4 for k=1, zero for k>1.
assert 2*sp.integrate((1-x)*(-sp.log(x)),(x,0,1))==sp.Rational(3,2)
assert 2*sp.integrate(sp.sin(x)**2/2,(x,0,sp.pi))**2==sp.pi**2/8
print('PASS rectangular J and full-interval normalization')
