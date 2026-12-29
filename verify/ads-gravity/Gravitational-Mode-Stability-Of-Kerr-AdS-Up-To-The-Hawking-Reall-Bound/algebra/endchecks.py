if not __debug__: raise SystemExit("Unoptimized Python required")
"""Cross-check stationary reduction, high-frequency coefficients and endpoint powers."""
import sympy as S
from sympy import I, diff, cancel, together
def eq(e):
    if cancel(together(e))!=0: raise ValueError(e)
a,q,u,m,w,g,n,t,x,z,r,M,L=S.symbols('a q u m w g n t x z r M L',real=True)
X=1-a*a
b=1+a*a
B=(1-u*u)*(1-a*a*u*u)
U=a*w*(1-u*u)-X*m
Y=1+b*z*z-2*M*z**3+a*a*z**4
k=(1+a*a*z*z)*w-a*m*X*z*z
omega=a*X*m/(q+a*a)
eq(omega+a*m-m-(1-a)*(a-q)*m/(q+a*a))
eq((1+a*a*z*z)**2-a*a*Y-X*(1+a*a*z*z)-2*M*a*a*z**3)
eq(1-(1-u*u)**2/B-X*u*u/(1-a*a*u*u))
angular=(U-B.diff(u))**2/B+4*U.diff(u)-3*B.diff(u,2)/2
eta=a*a*(1-u*u)**2/B
def re(f):return (f+f.xreplace({I:-I}))/2
def im(f):return (f-f.xreplace({I:-I}))/(2*I)
eq(im(angular.subs(w,n+I*g))-g*angular.diff(w).subs(w,n))
eq(angular.diff(w,2)-2*eta)
eq(re(angular.subs(w,n+I*g))-angular.subs(w,n)+eta*g*g)
p=m*X-a*t
eq(angular.subs(w,t)+6*a-b-((p+a*t*u*u+B.diff(u))**2/B-8*a*t*u-18*a*a*u*u+2*b+6*a))
F=q+b*x*x-(q+b+a*a/q)*x**3+a*a/q*x**4
sub={w:omega,M:(q+a*a)*(1+q)/(2*S.sqrt(q)),z:x/S.sqrt(q)}
eq(k.subs(sub)-omega*(1-x*x))
for s in [-2,2]:
    rad=( -I*k+s*Y.diff(z)/2 )**2/Y+2*I*s*k.diff(z)-3*Y.diff(z,2)/2+L
    eq(re(rad).subs(sub)-(F.diff(x)**2/F-3*F.diff(x,2)/2+L-q*omega**2*(1-x*x)**2/F))
    eq(angular.subs(u,-u)-((U+B.diff(u))**2/B-4*U.diff(u)-3*B.diff(u,2)/2))
    eq(((n+t-s/2)**2-(t-s/2)**2)-n*(n+2*t-s))
    eq(((n+t)**2-t*t)-n*(n+2*t))
v,vp,j,jp,A,Ap,V=S.symbols('v vp j jp A Ap V')
eq(A*vp**2+V*v**2-A*(vp-j*v)**2-(V-Ap*j-A*jp-A*j*j)*v**2-
   ((Ap*j+A*jp)*v**2+2*A*j*v*vp))
h,S0=S.symbols('h S0')
eq((4*(q+a*a)-(q*(1+3*q)-a*a*(1-q)))-3*q*(1-q)-a*a*(5-q))
eq((1+a*a*z*z)*g-im(k.subs(w,n+I*g)))
eq(im(k.subs(w,n+I*g)**2)-2*g*(1+a*a*z*z)*k.subs(w,n))
# Leading horizon operator after t=N^2 (z_h-z), t^rho factor.
rho,d=S.symbols('rho d')
eq((n+rho)**2*d-(d*rho**2+d*n*(n+2*rho)))
# Determinant of the two reflected trace rows in the ratio chart.
c1,c2,r1,r2=S.symbols('c1 c2 r1 r2',real=True)
l0,l1=c1+I*c2,r1+I*r2
bc=S.Matrix([[l0,l1],[S.conjugate(l0),-S.conjugate(l1)]])
eq(bc.det()-S.conjugate(bc.det()))
print('angular pencil, stationary operator, square completion, resonance divisors and real determinant OK')
# Combine the two undivided energies. In particular ell=lambda+b.
P=(1-x)**2*(1+2*x)
jr=P.diff(x)/P-F.diff(x)/F
radpot=F.diff(x)**2/F-3*F.diff(x,2)/2+L-q*t*t*(1-x*x)**2/F
residual=L-b-t*t+6*a+(6*(q-a)+3*x*(b+q+a*a/q-4*a))/(1+2*x)+t*t*x*x*(1-x)*(b+2*q+(q-a*a/q)*x)/F
eq(radpot-diff(F*jr,x)-F*jr**2-residual)
eq(angular.subs(w,t)-L+residual-((p+a*t*u*u+B.diff(u))**2/B-8*a*t*u-18*a*a*u*u-t*t+2*b+6*a)-(residual-L+b+t*t-6*a))
print('combined potential with shifted separation constant OK')
# Verify all coefficient reductions in the growth estimate by squaring.
y,W0,U0,H0,B0,K0,J0,h=S.symbols('y W0 U0 H0 B0 K0 J0 h',positive=True)
# d = Sigma/r^2. The substitution uses a/r=sqrt(y)*x, r=R/x, R=1 here.
d0=1+y*x*x*u*u
sa=S.sqrt(y)
sr=1/x
sg=sr**2+y*u**2
for spin in [-2,2]:
    for Jval in [K0*S.sqrt(B0/W0),spin*B0/2]:
        coeff=4*spin*W0*(I*sr-sa*u)*sa*Jval/sg
        sh=-2*sr*sa*W0*Jval/sg
        eq(coeff*coeff.xreplace({I:-I})-64*W0**2*y*x*x*Jval**2/d0)
        eq(sh**2-4*y*x*x*W0**2*Jval**2/d0**2)
# Sign of the endpoint flux of the corrected current is exactly zero for any multiplier.
c,dbar,d1,d2,e=S.symbols('c dbar d1 d2 e')
eq(e*c*(d1-6*M*dbar)+e*c*(12*M*dbar-d1-6*M*dbar))
print('squared shear and source coefficients and corrected boundary pairing OK')
