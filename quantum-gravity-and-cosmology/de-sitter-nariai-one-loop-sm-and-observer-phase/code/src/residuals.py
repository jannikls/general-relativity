"""Independent exact residual checks for the two arXiv sources, SymPy 1.14."""
import sympy as s
from sympy import symbols as sy, Rational as Q
def ck(tag,expr):
    v=s.factor(expr)
    print(tag, v)
    if v!=0:
        raise ValueError((tag,v))
D,a,b,u,t,l,c,p=sy('D a b u t l c p')
# IMS scalar gauge completion, where u is alpha-tilde. Normalize by (D-1)(D-2).
x,y,g,h=sy('x y g h')
H=(1-u)*l-D
shift=u*l*h/(g*H)
ck('IMS:401+409',-(l-D)*(x+shift*y)**2+u*l/g**2*(g*(x+shift*y)+h*y)**2
   -(-H*x*x+u*l/g**2*(l-D)*h*h/H*y*y))
M=s.Matrix([[(D-1)*(D-2)/(p*D)*(u*l-(l-D)), (c-1)*(D-2)*(D-1)*l*(l-D)/(p*D**2)],
            [(c-1)*(D-2),(D-2)/D*(-l+c*c*(l-D)/u)]])
ck('IMS:924:det',M.det()+(D-1)*(D-2)**2/(u*p*D**2)*(u*l-c*(l-D))**2)
ck('IMS:924:trace',M.trace()-(D-2)/(u*D)*(c*c*(l-D)-u*l)-(D-1)*(D-2)/(p*D)*(u*l-(l-D)))
n=sy('n')
ck('IMS:EucAlt:139',n-1+(n-2)*(D+n)-1-(n-2)*(D+n+1))
# Probe a singular gauge by adding a generic square. h=(a*g1+b*g2)Y_01.
k,w=sy('k w')
A=-a*a/4+k*((1-2*w)*b-2*w*a)**2
B=s.hessian(A,(a,b))
ck('dipole:det',B.det()+k*(1-2*w)**2)
ck('dipole:response',B.inv()[0,0]+2)
# Gauge fixing the entire n=1 polar sector leaves a local tensor block on S^2.
d,e,f=sy('d e f')
B=s.hessian((d*d+e*e+2*f*f-(d+e)**2)/2,(d,e,f))
src=s.Matrix([x*x,y*y,2*x*y])
ck('n=1:polar', (src.T*B.inv()*src)[0])
# STW dimensionless homogeneous action with Lambda*V/(32 pi G) stripped off
action=-8/(D-2)*(1+t*b)**((D-2)/2)+4*(1+t*a)*t*b*(1+t*b)**((D-4)/2)
ck('STW:633:stationary',s.diff(action,t).subs(t,0))
ck('STW:633:quadratic',s.diff(action,t,2).subs(t,0)/2-4*a*b-(D-4)*b*b)
ck('STW:645',(D-4)*(b+2*a/(D-4))**2-4*a*a/(D-4)-4*a*b-(D-4)*b*b)
# Differential algebra on the static background: x=tanh r, L=log cosh r
L,z=sy('L z')
F=1-x*x
def dr(h): return s.diff(h,x)*F+s.diff(h,L)*x
r=1-z*x-z*z/6
mu=Q(1,3)-z*z/2
ck('STW:780',s.series(1-2*mu/r-r*r/3,z,0,4).removeO()-z*z*F*(1+2*z*x/3))
R=2*x*L/3
ck('STW:931',dr(F)+x*F+F*x)
ck('STW:934',x*F-F*x)
ck('STW:955:exp',(-F+x*x)-x*x+F)
ck('STW:955:time',1-x*x-F)
ck('STW:1005',dr(dr(R))+2*F*(R-x))
tt=2*dr(dr(R))+2*x*dr(R)+5*(dr(F)+x*F)
rr=2*x*dr(R)+5*x*F
C2=2/F-1
ck('STW:1442',tt-F*x*(2*C2-4*L-5)/3)
ck('STW:1445',rr-F*x*(2*C2+4*L+13)/3)
ck('STW:1483+1489',(tt+rr)/4-x*(F+2)/3)
ck('STW:1507:double-zero',x*(F+2)-2+(x-1)**2*(x+2))
ck('STW:1548',((1-2*z/3)**2-(1+2*z/3)**2)/48+z/18)
def mixed(expr): return s.expand(expr).coeff(n,1).coeff(z,1)
Phi=(1+n/12)*(1+2*z*x)
rho=-L+n*Q(7,48)+z*R
ep=F*(1+7*n/24)*(1+2*z*R)
em=(1-7*n/24)*(1-2*z*R)/F
U2=2*(n/24+z*x)
Gtt=-dr(dr(Phi))+dr(rho)*dr(Phi)-ep*U2-n*(-F+z*tt)/12
Grr=dr(rho)*dr(Phi)+ep*U2-n*(F+z*rr)/12
ck('STW:1432:tt',mixed(Gtt)/2+F*x/6+x**3/18)
ck('STW:1432:rr',mixed(Grr)/2+x**3/18)
Rcur=-2*em*dr(dr(rho))
dU=(1-n/24)*(1-z*x)+(1-n/8)*(1-3*z*x)
rhs=n*(1-2*z*x)*(em*(rho*(-z*dr(F))+dr(rho)*(-z*F))-5*Rcur/24)
dilres=s.factor(F*mixed(Rcur-dU-rhs)/2+F*x*(-24*L+23)/24)
print('STW:1438 residual (zero required for match)',dilres)
if dilres!=0:
    raise ValueError(('STW:1438',dilres))
pressure=s.factor(F*x*(C2+2*L+13)/3-rr)
print('STW:1896 C0 rr minus 1445',pressure)
if s.factor(pressure-x*(2*L*(x*x-1)-x*x-1)/3)!=0:
    raise ValueError(('STW:1896',pressure))
# Euclidean cap: use stereographic u=tan(tau/2)
def dt(f): return (1+u*u)/2*s.diff(f,u)
sn=2*u/(1+u*u); cs=(1-u*u)/(1+u*u)
def cap(f): return sn**2*dt(dt(f))+sn*cs*dt(f)-(1-2*sn**2)*f
ck('STW:1770',cap(sn))
ck('STW:1774',cap((sn*s.log(1+cs)-u)/18)+sn**3/6)
# y=sinh(tau), C=cosh(tau); eliminate C^2 after differentiating
C=sy('C')
term=C*s.log(1-s.I*y)-(1+s.I*y)/C
dterm=s.diff(term,y)*C+s.diff(term,C)*y
ck('STW:1802',s.cancel(dterm-y*s.log(1-s.I*y)-(2+y*y)/(y+s.I)).subs(C**2,1+y*y).subs(C**4,(1+y*y)**2))
# Ingoing/outgoing identity using reflection: A=sin^2(pi Delta), B=sinh^2(pi omega).
ck('STW:2315+2384',b/(a+b)-2*b/(1+2*b-(1-2*a)))
P,r,M=sy('P r M')
fr=1-2*M/r+P**2/(4*r**2)-l*r**2/3
ck('STW:2409',4*r*r*(fr+r*s.diff(fr,r))-4*r*r*(1-l*r*r)+P**2)
ck('STW:2544',(-k)**2-Q(3,2)*(-k)**2+k*k/2)
print('checks completed')
