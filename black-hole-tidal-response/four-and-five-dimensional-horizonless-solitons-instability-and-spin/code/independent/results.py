"""Independent algebra. No package imports or floating-point decisions."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sympy as s
from sympy import Rational as Q
def eq(tag,p,q=0):
    v=s.factor(s.cancel(p-q))
    if v!=0: raise ValueError(tag,v)
    print(tag,'OK')
def digits(tag,p):print(tag,s.N(p,30))
def pos(tag,p):
    if not bool(p>0): raise ArithmeticError(tag,p)
    print(tag,'positive')
r,t,x,p,M,D,j,H=s.symbols('r t x p M D j H',real=True)
# t=1/R. For either sign, use the leading inversion of R^2=r^2+sign*p^2(1-cos^2 theta).
for sign in [1,-1]:
    ratio=1-sign*p**2*(1-x**2)*t**2/2
    G=ratio**2+(p*p-1-p*p*(x/ratio)**2)*t*t
    y=(4*M*t*ratio+(4*D*p*x/ratio+H+4*j*j)*t*t)/G-4*j*j*(ratio-t)**2*t*t/G**2
    y=y.series(t,0,4).removeO()
    tt=(-1+y/2-3*y*y/8+5*y**3/16).expand()
    eq('dipole sign '+str(sign),tt.coeff(t,2).coeff(x,1),2*D*p)
    raw=tt.coeff(t,3).coeff(x,2)/3
    eq('raw quadrupole sign '+str(sign),raw,(2-sign)*p*p*M/3)
    print('raw quadrupole',s.factor(raw))
eq('mass centering',raw-(p*D)**2/M,p**2*(M-D*D/M))
# Static trial directly integrated in r from contraction with Delta_L.
v=(1000+(2-3/r)**2*(-521+793/r-355/r**2))/r**4
P=r*(r-1); f=1-1/r
b=s.cancel(s.diff(P*v,r)/(2*r-3)); a=-v-2*b
eq('bolt',a.subs(r,1),v.subs(r,1))
eq('removable interior',s.diff(P*v,r).subs(r,Q(3,2)))
eq('constraint',s.diff(v,r)+s.diff(f,r)*(v-a)/(2*f)+2*(v-b)/r)
entries=[a,v,b,b]
def lap(h):return -s.diff(P*s.diff(h,r),r)/r**2
def integral(q):return s.integrate(s.cancel(q),(r,1,s.oo))
kin=sum(h*lap(h) for h in entries)
conn=(a-v)**2*s.diff(f,r)**2/(2*f)+4*f*(v-b)**2/r**2
curv=-4*(a*v+b**2-a*b-v*b)/r**3
norm=integral(sum(h**2 for h in entries)*r*r)
energy=integral((kin+conn+curv)*r*r)
print('direct H,N',energy,norm)
eq('trial quotient',energy/norm,-Q(5177870506,6746128421))
rate=s.sqrt(-energy/norm)/4
pos('trial bound',rate-Q(219022,10**6))
digits('rate floor',rate)
digits('R km at 10 nominal solar masses',Q(80*132712440000000000000,299792458**2*1000))
# Inverse directly on jets of the regular scalar, including TT reconstruction.
u=s.symbols('u'); y=s.Function('y')(r); d=4*r-3
yy=((2*r-3)*y.diff(r)+(u*r*r*d-2)*y)/(P*d)
def reduce(expr):
    for n in (3,2): expr=expr.subs(y.diff(r,n),yy.diff(r,n-2))
    return s.cancel(expr)
v=(y-(2*r-3)*y.diff(r)/2)/(r*r*u*d)
b=reduce(s.diff(P*v,r)/(2*r-3)); a=-v-2*b
eq('inverse y',reduce((4*r-4)*a-2*b),y)
eq('inverse radial',reduce(lap(v)+(v-a)*s.diff(f,r)**2/(2*f)+4*f*(v-b)/r**2-2*(a-b)/r**3+u*v))
eq('inverse angular',reduce(lap(b)+2*f*(b-v)/r**2+(a+v-2*b)/r**3+u*b))
print('angular inverse denominator',s.factor(s.denom(b)))
k,S,B=s.symbols('k S B',positive=True)
eq('scalar norm',(2*S+16*M**2)/(16*M**2),1+2/k+(S-16*M**2/k)/(8*M**2))
F=lambda n:s.integrate(t**(-9-n)*(1-t**3),(t,1,s.oo))
eq('phase kernel',F(2)/F(0),Q(4,7))
for alpha in [1,2,3]:
    ref=Q(5,96)*alpha*F(2)/F(0)*12500
    print('GW ratio',ref,ref.evalf(15))
eq('chain',(4-(1+(1+2*S)))+(1+2*S),3)
# GH rank-one test by discriminant of a binary quadratic, calculated before normalization.
y=s.symbols('Y',positive=True)
c=4*s.sqrt(y)/(y*y-3)
U,V=1/(c*(r+x)),1/(c*(r-x)); g=1/s.sqrt(y)
A=U-V; K=-g-U-V; L=-A; N=g*y*y-U-V
C=s.det(s.Matrix([[A,K],[K,-L]])+t*s.Matrix([[K,-L],[-L,N]]))
I=-s.discriminant(C,t)/4
m=(y*y-3)*(3*y*y-1)/(8*y*y); J=2/c**2; cot=(y*y-1)/(2*y)
G=r*r-x*x
W=G*(G+4*m*r+12*J*cot+4*J**2)-4*J**2*(r-1)**2
eq('physical GH discriminant',I*G**2,W)
eq('separation equation',g*(y*y-3),4/c)
eq('GH scalar sign',K**2+A*L,(g+2*U)*(g+2*V))
eq('chi supremum',s.limit(J/m**2,y,s.sqrt(3),dir='+'),3*s.sqrt(3)/8)
wt=Q(7,4)
for name,q,value in [('M',m,Q(131,6272)),('J',J,Q(1,3584)),('c²',c*c,7168),('chi',J/m**2,Q(10976,17161)),('kappa',-m*m/J**2,-Q(274576,49))]:
    eq(name,q.subs(y,wt),value);print(name,value,s.N(value,18))
h,l=s.symbols('h l')
for q in [W,(r+1)*W-4*J**2*(1-x*x)*(r-1)]:
    poly=s.Poly(q.subs({r:h+1,y:wt}).subs(x**2,1-l).expand(),h,l)
    if any(v<=0 for v in poly.coeffs()): raise ArithmeticError(poly)
    print('GH positive coefficients',len(poly.coeffs()))
# Twist curl of the two-centre potential.
t1=1/(r+x); t2=1/(r-x); omega=2*(r-1)*(1-x*x)/G
def curl(z):return -s.diff(t1,z)+s.diff(t2,z)-2*(t1*s.diff(t2,z)-t2*s.diff(t1,z))
eq('curl r',s.diff(omega,x),(r*r-1)*curl(r))
eq('curl x',s.diff(omega,r),-(1-x*x)*curl(x))
b=s.sqrt(4+s.sqrt(17)); f=2*x*(x*x-3)/(3*x*x-1)**2
eq('constrained derivative',s.diff(f,x),6*(1+8*x*x-x**4)/(3*x*x-1)**3)
eq('optimum',b**4-8*b*b,1)
digits('b',b);digits('constrained',f.subs(x,b))
m=(3*b**2-1)/2; jj=(b**3-3*b)/2; dd=s.sqrt(m*m+jj*jj)
# v=B/2, L*u+C*v=A/2 from z1 and z2
R1=s.sqrt((m-dd)**2+jj**2);R2=s.sqrt((m+dd)**2+jj**2)
eq('phase 1 squared',jj**2*(1+b*b)**3,R1**2*R2**2)
eq('phase 2',2*m*(m-dd)+2*jj**2,R1**2)
digits('p=2 ceiling',4-2*s.sqrt(3));digits('bolt slice bound',1/(s.sqrt(6)+s.sqrt(7)))
digits('BPS supremum',3*s.sqrt(3)/8)
for k0 in [2,3]:
    a=Q(1,100); val=Q(k0**2,k0**2-1)*27*(1+a)**2/(3+4*a)**3
    pos('n=0 overspin',val-1)
    print('n=0',k0,val,s.N(s.sqrt(val),15))
T=(s.sqrt(15)-s.sqrt(3))/(s.sqrt(15)+s.sqrt(3))
digits('JMaRT (3,1)',4/s.sqrt(15)*(1+T)/(1+T**Q(2,3))**Q(3,2))
print('positive gap factor',s.factor((1+t*t)**3-(1+t**6)*(1+t**3)**2))
eq('tube normalization',Q(27,8)*(S*S/B)**2/(2*S)**3,27*S/(64*B*B))
print('PASS')
