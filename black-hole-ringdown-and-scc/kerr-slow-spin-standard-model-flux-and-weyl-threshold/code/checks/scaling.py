"""Exact coefficient test of the two rescalings. Run with SymPy on linuxB."""
import sympy as S
I=S.I
a,y,t,s,u,m,z,D,r,omega,Q,Delta,Dr,K,Kp=S.symbols("a y t s u m z D r omega Q Delta DeltaPrime K Kp",positive=True)
def exact(e,tag):
    if not (S.cancel(S.together(e))==0): raise ValueError(tag)
    print(tag,"PASS")
# Derivative and multiplication coefficients after gauge conjugation.
P=-(s*Dr+I*K)/Delta
Pp=-(2*s+I*2*r*omega)/Delta-P*Dr/Delta
lam=Q-s*(s+1)
exact(2*Delta*P+(s+1)*Dr-((1-s)*Dr-2*I*K),"radial first derivative")
exact(Delta*(Pp+P**2)+(s+1)*Dr*P+(K**2-I*s*Dr*K)/Delta+4*I*s*omega*r-lam-
      ((4*s-2)*I*omega*r-Q+s*(s-1)),"radial potential")
R=a*a/(1+D)
eps=1/(2*S.sqrt(omega*D))
pa=2*R*S.sqrt(omega/D)
w=S.sqrt(omega/D)
exact((R+z/w)**2*omega-R**2*omega-D*(pa*z+z*z),"inner frequency")
exact(-eps*w*w*(z/w)*(z/w-2*D)-z*(1-eps*z),"radial second derivative")
exact(-eps*w*((1-s)*2*(z/w-D)-2*I*D*(t+pa*z+z*z))-((1-s)*(1-2*eps*z)+I*(t+pa*z+z*z)),"radial drift")
exact(-eps*((4*s-2)*I*omega*(R+z/w)-Q+s*(s-1))-(eps*(Q-s*(s-1))-I*(2*s-1)*(z+pa/2)),"radial scaled potential")
x=a*u/y**2
c=y**6/a**3
exact((m+s*x)**2/(1-x*x)+c**2*(1-x*x)+2*c*s*x+s*s-2*c*m-
      ((m+s*x-c*(1-x*x))**2/(1-x*x)+4*c*s*x+s*s),"angular square")
h=a/y**2
eta=((1-D)*t+y**6/(1+D)**2-y**6/4)/y**2
alpha=(t-y**6/4)/y**2
exact((h*(m+s*x-c*(1-x*x))).subs(m,(y**6/a**2+y**6/(1+D)**2-D*t)/a)-(u*u-alpha+eta+s*h*h*u),"angular site and offset")
exact(h*h*4*c*s*x-4*s*u,"angular tilt")
exact(a**6*(6*y**5/a**4)/h/(4*D)-S.Rational(3,2)*y**9*a/(D*y*y),"lattice measure")
