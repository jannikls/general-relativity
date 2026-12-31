"""Differentiate the intrinsic area on cuts transported by the null generators."""
import sympy as sp
r,s,a,z,u,Y,P,Q,T,J,K=sp.symbols('r s a z u Y P Q T J K', real=True)
# u=sin^2 theta. P=y_psi, Q=y_theta, J=y_psipsi, K=(sin theta y_theta)_theta/sin theta.
p=1+s;A=2*p;om=a/A;k=s/A
D=(r-p)*(r-1+s);B=r*r+a*a;S=B-a*a*u
def reduce(e):
 n,d=sp.cancel(e).as_numer_denom()
 return sp.factor(sp.rem(n,a**2+s**2-1,a)/d)
def verify(n,e):
 r=reduce(e);print(n,r);assert r==0
# Covariant and inverse metric in ingoing coordinates, check product
g=sp.Matrix([[-1+2*r/S,1,0,-2*a*r*u/S],[1,0,0,-a*u],[0,0,S,0],[-2*a*r*u/S,-a*u,0,(B**2-D*a*a*u)*u/S]])
inv=sp.Matrix([[a*a*u,B,0,a],[B,D,0,a],[0,0,1,0],[a,a,0,1/u]])/S
for i,y in enumerate(g*inv-sp.eye(4)):verify('inverse '+str(i),y)
# Tangent frame of a deformed cut, v fixed. Generator uses F_v in the unrotated basis.
M=sp.Matrix([[0,0],[z*Q,z*P],[1,0],[0,1]])
def linear(e):return sp.diff(e.subs(r,p+z*Y),z).subs(z,0)
n=sp.Matrix([z*(-k*Y+om*P),1,-z*Q,-z*P])
verify('linear null',linear((n.T*inv*n)[0]*S))
v=(S*inv*n).applyfunc(sp.cancel)
# background numerator of k^psi and k^theta vanishes, denominator reduces to A.
verify('rotation', (v[3]-om*v[0]).subs({r:p,z:0}))
S0=A-a*a*u
psi=linear(v[3]-om*v[0])/A;theta=linear(v[2])/A
verify('polar drift',theta+Q/A)
verify('azimuthal drift',psi+(2*om*p+k*a*S0/A)*Y/A+S0**2*P/(A**3*u))
det=sp.factor((M.T*g*M).det())
area=(2*p/A-a*a*s*u/A**2)*Y-a*S0*P/A**2
verify('log area',linear(det)/(2*u*A**2)-area)
op=A*(k*area-K/A+psi.subs({P:J,Y:P},simultaneous=True))
target=-K-S0**2*J/(A**2*u)-(2*om*p+2*k*a*S0/A)*P+(s-s**2*(1-s)*u/(4*(1+s)))*Y
verify('full variation',op-target)
verify('axis potential',op.subs({P:0,J:0})+K-s*(1-s*(1-s)/(4*(1+s))*u)*Y)
xi=sp.Matrix([1,0,0,om])
verify('tangent norm',linear((xi.T*g*xi)[0])+2*k*Y*S0/A)
# Static area derivative, including radial weighting
x=sp.symbols('x')
verify('constant-radius derivative',sp.integrate((A*area/2).subs({P:0,Y:1,u:1-x*x}),(x,-1,1))-(2*p-a*a*s/(3*p)))
