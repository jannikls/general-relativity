"""Leading PN isolated S_2^2 sector. No imported phase or radiation coefficients."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as sp
from itertools import product, permutations
Q=sp.Rational
r,z,x,S,v,w,H,X,eps=sp.symbols("r z x S v w H X eps",positive=True)
z=sp.Symbol("z",real=True)
def report(k,value,expect=None):
    value=sp.factor(value)
    if expect is not None:assert sp.simplify(value-expect)==0,(k,value,expect)
    print(k,"=",value)
    return value
# M_total=1. Derive the relative offset coupling by differentiating
# a translated dipole g_tphi, with normalization checked by its twist.
twist=2*S*sp.legendre(2,x)/r**3
assert sp.simplify((S/2)*sp.diff(2*z/(r*r+z*z)**Q(3,2),z)*(-1)
                   -twist.subs({x:z/sp.sqrt(r*r+z*z),r:sp.sqrt(r*r+z*z)},simultaneous=True))==0
drag=-(S/2)*sp.diff(-2*r**2/(r*r+z*z)**Q(3,2),z)
report("d_z g_tphi at z=0",drag.diff(z).subs(z,0),-3*S/r**3)
# Stationary vacuum Ernst equation at leading isolated second order.
def lap(f):return (sp.diff(r**2*f.diff(r),r)+sp.diff((1-x**2)*f.diff(x),x))/r**2
assert sp.simplify(lap(twist))==0
src=twist.diff(r)**2+(1-x*x)/r**2*twist.diff(x)**2
df=0
for j in range(0,5):
    L=sp.legendre(j,x)
    coeff=sp.integrate(src*r**8*L,(x,-1,1))*(2*j+1)/2
    df-=coeff*L/(30-j*(j+1))/r**6
assert sp.simplify(lap(df)+src)==0
report("delta f",df,-twist**2/2)
a=report("equatorial L self coefficient",-df.subs(x,0)*r**6/(2*S**2),Q(1,4))
# H=S_2/m1, in total-mass units. X tracks the hypothesized finite-mass
# continuation of the self term. Only X=1 is fixed by the vacuum calculation.
L0=r**2*w**2/2+1/r
V=-z*z/(2*r**3)+z*drag.diff(z).subs(z,0)*H*w/S+a*X*H**2/r**6
z0=report("stationary offset",sp.solve(V.diff(z),z)[0],-3*H*w)
V=sp.factor(V.subs(z,z0))
circ=lambda expr:sp.factor(expr.subs({r:v**-2,w:v**3}))
dr=-circ(V.diff(r)/L0.diff(r,2))
dE=circ((w*L0.diff(w)-L0).diff(r))*dr+circ(w*V.diff(w)-V)
d=report("cylindrical radius fractional",dr*v**2/(H**2*v**10))
e=report("relative energy",dE/(-v**2/2)/(H**2*v**10))
u=report("cos xi coefficient",circ(z0/r)/(H*v**5))
R=report("test spherical radius fractional",(d+u**2/2).subs(X,1),Q(19,2))
report("test -nu E_nu absolute",2*e.subs(X,1),-57)
# Radiative source moments. Scale lengths, frequencies and reduced mass out.
# The orbital mass quadrupole is evaluated for arbitrary rho,Z.
t,rho,Z=sp.symbols("t rho Z",real=True)
n=sp.Matrix([sp.cos(t),sp.sin(t),0])
ez=sp.Matrix([0,0,1])
idx=range(3)
def stf2(a,b):
    return (a*b.T+b*a.T)/2-sp.eye(3)*a.dot(b)/3
def norm2(A,k):
    return sp.expand_trig(sum(u.diff(t,k).subs(t,0)**2 for u in A)).expand()
orbit=lambda r,h:stf2(r*n+h*ez,r*n+h*ez)
F0=report("unit circular I2''' squared",norm2(orbit(1,0),3),32)
report("geometric flux ratio",norm2(orbit(rho,Z),3)/F0,rho**4+rho**2*Z**2/16)
# Derive moving current's source moments directly as derivatives of
# STF test polynomials. A unit dipole with J=ez at b has current
# curl(ez delta_b)/2, boosted density -2 (V cross ez).grad(delta_b).
# A unit GH quadrupole is (1/2) d/db_z of this dipole.
y=sp.Matrix(sp.symbols("y0:3"))
b=-n
Vb=b.diff(t)
def on_body(poly):return poly.subs(dict(zip(y,b)))
def current(vec):
    return on_body((vec[1].diff(y[0])-vec[0].diff(y[1])).diff(y[2])/4)
def density(poly):
    return on_body(sum(Vb.cross(ez)[k]*poly.diff(y[k],y[2]) for k in idx))
def delta(i,j):return int(i==j)
def hat3(i,j,k):
    return y[i]*y[j]*y[k]-y.dot(y)*(delta(i,j)*y[k]+delta(j,k)*y[i]+delta(k,i)*y[j])/5
def mass(i,j):
    return density(stf2(y,y)[i,j])-Q(20,21)*current([hat3(i,j,k) for k in idx]).diff(t)
I=sp.Matrix(3,3,mass)
assert I==-Q(4,3)*stf2(n,ez)
def raw(i,j,k):
    return current([y[i]*y[j]*y.cross(sp.eye(3)[:,l])[k] for l in idx])
def sym(i,j,k):return sum(raw(*u) for u in permutations((i,j,k)))/6
tr=[sum(sym(j,j,i) for j in idx) for i in idx]
J=[sym(i,j,k)-(delta(i,j)*tr[k]+delta(i,k)*tr[j]+delta(j,k)*tr[i])/5
   for i,j,k in product(idx,repeat=3)]
# Cross-check all components using a finite pair of opposite spins.
h=sp.symbols('h',positive=True)
I2=sp.zeros(3); jt=[0]*27
for sign in [1,-1]:
    pos=b+sign*h*ez
    spin=sign*ez/(4*h)
    I2+=Q(8,3)*stf2(pos,Vb.cross(spin))-Q(4,3)*stf2(Vb,pos.cross(spin))
    for k,ijk in enumerate(product(idx,repeat=3)):
        for i,j,l in permutations(ijk):
            jt[k]+=(pos[i]*pos[j]*spin[l]-(delta(i,j)*pos.dot(pos)*spin[l]
                       +2*delta(j,l)*pos.dot(spin)*pos[i])/5)/3
assert all(sp.expand(a-b)==0 for a,b in zip(I,I2))
assert all(sp.expand(a-b)==0 for a,b in zip(J,jt))
print("all 9 + 27 components agree with opposite-spin pair")
Fi=report("I2 additional flux",norm2(orbit(1,u*eps)+eps*I,3).coeff(eps,2)/F0,Q(121,144))
Fj=report("J3 additional flux",norm2(J,4)*Q(5,84)/F0,Q(1,504))
# Standard SPA (second derivative wrt f equals 2pi dt/df).
amp=lambda j:Q(j,3)*(Q(j,3)-1)
fac=report("SPA multiplier",amp(-5)/amp(5),4)
def phase(f):return fac*(6*e.subs(X,1)-f)
fm=report("printed Eq6 flux correction",4*R+(-1+1)*u**2,38)
report("printed Eqs3-6 -> phase",phase(fm),-836)
report("effective flux coefficient required for magnitude 908",sp.solve(phase(x)+908,x)[0],56)
report("formal replacement sin^2 -> 1+cos^2",phase(4*R+2*u**2),-908)
orb=report("geometric flux test",4*d.subs(X,1)+u**2/16,Q(329,16))
report("geometric phase test",phase(orb),-Q(3065,4))
f=report("total relative flux correction",4*d+Fi+Fj)
report("test flux correction",f.subs(X,1),Q(7003,336))
report("test phase correction",phase(f.subs(X,1)),-Q(64459,84))
report("finite-X ansatz phase",fac*(6*e-f),-Q(60763,84)-44*X)
# Repeat energy balance for the tide, with the time-varying part only
# in interference with the radiative mass quadrupole.
L0t,L2t=sp.symbols("Lambda20 Lambda22")
T=orbit(1,0)
T0=sp.diag(Q(1,6),Q(1,6),-Q(1,3))
assert sp.simplify(sp.trace(T0*T0)/sp.trace(T*T))==Q(1,4)
Vt=Q(3,2)*(1-X)*X**4*(L0t+3*L2t)/(4*r**6)
dt=-circ(Vt.diff(r)/L0.diff(r,2))
et=(circ((w*L0.diff(w)-L0).diff(r))*dt-circ(Vt))/(-v**12/2)
ft=4*dt*v**2/v**10+6*L2t*X**4
gt=report("tidal phase",fac*(6*et-ft),-6*X**4*((4+33*(1-X))*L2t+11*(1-X)*L0t))
report("isotropic",gt.subs(L0t,L2t),-24*(12-11*X)*X**4*L2t)
print("flux PASS")
