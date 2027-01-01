"""Polynomial verification over Q. No numerical parameter sampling here."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
from sympy import Rational as Q
import sys
print('sympy',s.__version__,sys.version)
def identity(tag,expression):
    assert s.cancel(expression)==0,tag
    print('PASS',tag)
x,t,d,p,a,b,u,w,P,n,c,S=s.symbols('x t d p a b u w P n c S')
h=p+1-d
q=(p+1)*(d-1)/h
F=x*(x+2)+d*t*(2-t)
A=F+2*p*(x+d*(2-t))
B=F+2*q*(x+d*t)
C2=4*d*q**2/(p+1)*(x+(p+1)*t)**2
G=A-2*q*(x+d*t+2*h)
V=F+2*p*(x+(p+1)*(2-t))
cc=(1+a)*(1+b)
ss=a*b
E=A*(B*cc-F*(a+b+2*ss))+F*G*ss
HH=(A+a*(A-G))*(A+b*(A-G))
identity('G polynomial continuation',A*F-C2-B*G)
identity('G north',G.subs({x:0,t:0})-4*h)
identity('G south',G.subs({x:0,t:2})+4*q*(p+1))
identity('Schur determinant',G*E+A*C2*cc-HH*F)
identity('positive compact determinant',E-A*B-2*q*(a+b)*A*(x+d*t)-
         4*q*ss*((d-1)*x**2+(p*d-h)*(2*x+d*t*(2-t))))
identity('gap',p*d-h-(d-1)*(p+1))
v2=d*(d-1)**2*(p+1)*ss/(p*h**3)
j2=h*q*q*ss/(p*d*(p+1))
identity('V frame shift',V-A-2*p*h*(2-t))
identity('north square',v2*h**2/d**2-j2)
# In the orthogonal frame a_raw = u + v0*s1*s5*w and b_raw = -w.
# N is homogeneous quadratic plus a term linear in w. Check every coefficient
# against F*(u^2+w^2-1)+2*x*L+(1-t/2)*Nn+t/2*Ns.
identity('norm constant',-G-(-F+2*x*(-p+q)-2*(2-t)*h+2*t*q*(p+1)))
identity('norm u2',A-F-2*x*p-2*(2-t)*p*d)
identity('norm uw / (v0*s1*s5)',-2*(V-A)+4*p*d*(2-t)*h/d)
identity('norm w / (n*q*c1*c5/sqrt(p+1))',-4*(x+(p+1)*t)+4*x+4*t*(p+1))
Z=F+2*q*(cc-ss)*x+2*p*d*(2-t)*j2+2*t*q*(d*cc-ss)
identity('norm w2 times A',E+v2*(V-A)**2-A*Z)
z=s.symbols('z')
D=(d-1)*(p+1)/d
identity('slope D upper gap',p-D-h/d)
identity('critical upper cost',h*q**2/d*z**2-D*q*z**2)
identity('south root slope',1-2*(1-z)+(p+1)*((1-z)**2/d-z**2)-
         (h*(1-z)**2/d-p*z**2))
identity('south root conversion',q*(h*(1-z)**2/d-p*z**2)-D*(1-z)**2+p*q*z**2)
# Family separation.
rho=x+1
M=(p+q*(1+a+b))/2
M1=d*(q*(1+a+b)-p)/2
J2=p*(1+p)*d*(d-1)**2*cc/h
charge=p*(p**2+d-1)/(p+q)+q*(q**2+d-1)/(p+q)*(cc+ss)+q**2*(a*(1+a)+b*(1+b))
rhs=rho**2+4*M*rho+8*M**2-2*charge+d-1+8*J2/(d*(rho+1))-d*(1-t)**2-4*M1*(1-t)
identity('full family separation',(rho+1)*E-4*J2*x*t*(2-t)-F*(rho+1)*rhs)
sol={d:4,p:5,a:Q(2,3),b:Q(10,3)}
def val(e): return s.factor(e.subs(sol))
assert [val(i) for i in [q,M,M1,J2,charge]]==[9,25,80,3900,1780]
print('q M |M1| J2 Q2',*[val(i) for i in [q,M,M1,J2,charge]])
aa=Q(3,22)*s.sqrt(130)
bb=-s.sqrt(1560)/110
Aw,Fw,Gw,Ew=map(val,[A,F,G,E])
N=Aw*(aa+s.sqrt(val(v2))*val(V)/Aw*bb)**2-Gw+2*s.sqrt(1560)*(x+6*t)*bb+Ew/Aw*bb**2
N=s.cancel(N)
identity('minimal negative certificate',1210*N+937*Fw+9430*x+200*t+320)
print('N =',N)
for pole in (0,2):
    vals=[e.subs({x:0,t:pole}) for e in [N,val(HH),Ew,Gw]]
    print('pole',pole,'N HH E G',vals,'norm',s.simplify(vals[0]/s.sqrt(vals[1])))
Y=s.symbols('Y')
legacy=s.cancel((-1210*N*Aw*val(B)).subs(t,2*Y/(1+Y))*(1+Y)**6)
co=s.Poly(legacy,x,Y).coeffs()
assert len(co)==47 and min(co)==937
print('legacy expansion',len(co),min(co))
v=s.symbols('v')
asym=s.series((Ew/Fw**2).subs({x:1/v-1,t:1-c}),v,0,3).removeO().expand()
potential=s.series(-s.log(asym)/4,v,0,3).removeO().expand()
print('E/F^2',asym,'potential',potential)
identity('metric charge',potential+25*v-(890+80*c)*v**2)
# STF translation from the assumed raw tower. c=cos(theta), axis sign as in report.
delta=val(M1/M)
rawM=[25,80,100,320,400]
rawS=[0,1,0,4]
def transform(seq):
    return [s.expand(sum(s.binomial(i,k)*(-delta)**(i-k)*seq[k] for k in range(i+1))) for i in range(len(seq))]
masses,currents=map(transform,[rawM,rawS])
print('centered M',masses,'S/J',currents)
assert -masses[2]*25/3900==1 and currents[3]/(-Q(3900,625))==-Q(217,39)
print('S3 phase factor',s.N(440*s.sqrt(3900)*(currents[3]+Q(3900,625))/25**4,24))
# Check the ODE used in the solver by exact substitution.
j,mu,k,L,g,beta=s.symbols('j mu k L g beta')
r=(1+z)/(1-z)
M=(beta+1)/(2*j)
grad=(1-z)**2/2
lp=j+beta/(1+r)+mu*grad/z
pot=-j**2*(r**2+4*M*r+k)+2*g**2/(r+1)-2*mu**2/(r-1)-L
identity('Leaver zeroth order',(r**2-1)*(grad*lp.diff(z)+lp**2)+2*r*lp+pot-
         (beta*(1-2*j+2*mu)+4*j*mu-mu**2+g**2-j**2*(k+1)-L+z*((beta-mu)**2-g**2)))
identity('Leaver first derivative',(r**2-1)*(grad*grad.diff(z)+2*grad*lp)+2*r*grad-
         (1+2*mu+z*(-2+4*j+2*beta-4*mu)+z*z*(1-2*beta+2*mu)))
identity('Leaver second derivative',(r**2-1)*grad**2-z*(1-z)**2)
print('PASS all exact checks')
