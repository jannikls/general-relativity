"""Drift-only response using arXiv:2610.09847v2, (2.2), (5.6),(5.9),(5.20)-(5.22)."""
import sympy as s
if not __debug__: raise RuntimeError("Enable assertions")
r,x,v,w=s.symbols('rho x v w',real=True)
q,R,G=s.symbols('q R G',positive=True)
p=1-x*x
f=1+r*r
# Use Sadhukhan orientation throughout, A_phi=P*x, a_tau=-P*x*v.
P=q/2
a=-P*x*v
u=R**2*p*(v-w)
T=q*(2*r**2-1)/(96*s.pi**2*R**6*f**2)*u
# J^tau = -1/sin(theta) d_theta(sin(theta) T^tau_phi/F_theta_phi)
J=s.diff(-T/P,x)
j=-J
work=s.factor(2*s.pi*R**4*s.integrate(-w*T+a*j,(x,-1,1)))
print("drift work density",work)
assert s.factor(work-q*(2*r**2-1)*(w-v)**2/(36*s.pi*f**2))==0
assert s.cancel(work.subs({v:0,r:0,w:1})+q/(36*s.pi))==0
assert work.subs({v:0,r:1,w:1})>0
classical=2*R**2*(v-w)**2/(3*G*f)
ratio=s.factor(work/classical)
print('ratio',ratio)
assert s.factor(24*s.pi*R**2*ratio/(q*G)+1-3*r**2/f)==0
print("PASS reciprocal current and both drift signs")
