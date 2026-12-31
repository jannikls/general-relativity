"""Exact check at arbitrary rho,theta. Lowered curvature in bivector basis.
Work in coordinates time, rho, theta, phi. Use t=tan(theta/2) for coefficients.
Order entries as 1, epsilon, spin, epsilon*spin. Scale m by sqrt(2)."""
import sympy as S
from itertools import combinations, product
from functools import cache
s,t,e,a,c=S.symbols('s t e a c', real=True)
I=S.I
r=1+s
U=r/s+e*s*c
J=a*(e/s-c/s**2)
def curl(v):return S.factor(U*J.diff(v)-J*U.diff(v))
ds=2*(1-c*c)*curl(c)
dc=-2*s*s*curl(s)
W=S.factor(S.integrate(dc,(c,1,c)))
print('integrated W',W,flush=True)
if S.cancel(W.diff(s)-ds)!=0 or W.subs(c,-1)!=0: raise ValueError('incompatible curl')
print('omission residual',S.factor((W+2*a*e**2*s*(1-c*c)).diff(s)-ds))
C=(1-t*t)/(1+t*t); T=2*t/(1+t*t)
class D:
    def __init__(self,*x):
        self.v=tuple(map(S.sympify,x))+(S.S.Zero,)*(4-len(x))
    def fix(self):
        return D(*[S.factor(z) for z in self.v])
    def __add__(self,b):
        if not isinstance(b,D):b=D(b)
        return D(*[x+y for x,y in zip(self.v,b.v)])
    __radd__=__add__
    def __mul__(self,b):
        if not isinstance(b,D):return D(*(x*b for x in self.v))
        x,y,z,w=self.v; h,i,j,k=b.v
        return D(x*h,x*i+y*h,x*j+z*h,x*k+y*j+z*i+w*h)
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,b):return self+(-b)
    def d(self,k):
        if k not in [1,2]:return D()
        return D(*[x.diff(s) if k==1 else x.diff(t)*(1+t*t)/2 for x in self.v])
def check(f):
    if any(S.simplify(z) != 0 for z in f.fix().v):raise ArithmeticError(f.fix().v)
ind=range(4)
pairs=list(combinations(ind,2))
Y=D(r,s*s*C); Z=D(1/r,-s*s*C/r**2)
w=D(0,0,W.coeff(a).subs({c:C,e:0}),W.diff(a,e).subs({c:C,e:0}))
g={(0,0):-Z*Z*s**2,(1,1):Y*Y*s**-2,(2,2):Y*Y,(3,3):Y*Y*T**2}
g[0,3]=g[3,0]=g[0,0]*w
gi={(0,0):-Y*Y*s**-2,(1,1):Z*Z*s**2,(2,2):Z*Z,(3,3):Z*Z*T**-2}
gi[0,3]=gi[3,0]=-gi[3,3]*w
@cache
def dg(i,j,k):return g.get((i,j),D()).d(k)
@cache
def con(i,j,k):
    return (dg(i,j,k)+dg(i,k,j)-dg(j,k,i))*S.S.Half
@cache
def R(i,j,k,l):
    h=(dg(i,l,j).d(k)+dg(j,k,i).d(l)-dg(i,k,j).d(l)-dg(j,l,i).d(k))*S.S.Half
    return (h+sum(b*(con(u,i,l)*con(v,j,k)-con(u,i,k)*con(v,j,l)) for (u,v),b in gi.items())).fix()
ric={(j,l):sum(b*R(i,j,k,l) for (i,k),b in gi.items()).fix() for j,l in product(ind,repeat=2)}
print('Ricci done',flush=True)
# Orthonormal frame with an azimuthal boost selected to align at epsilon=0.
v=D(0,0,T/s); rot=D(1,0,-I*C/r)
E0=[Y*(1/s),D(),D(),D()]
E1=[D(),Z*s,D(),D()]
E2=[D(),D(),Z,D()]
E3=[-w*Z*(1/T),D(),D(),Z*(1/T)]
def vector(*terms):return [sum(k*f[j] for k,f in terms).fix() for j in ind]
L=vector((r/s,E0),(r/s,E1),(v*(r/s),E3))
N=vector((s/(2*r),E0),(-s/(2*r),E1),(v*(s/(2*r)),E3))
M=vector((rot,E2),(rot*I,E3),(rot*v*I,E0))
B=[D(*[x.conjugate() for x in d.v]) for d in M]
def dot(x,y,G=ric):return sum(u*x[i]*y[j] for (i,j),u in G.items()).fix()
for i,X in enumerate([L,N,M,B]):
    for j,Y0 in enumerate([L,N,M,B]):check(dot(X,Y0,g)-((-1 if i<2 else 2) if i^1==j else 0))
def wedge(x,y):return {p:(x[p[0]]*y[p[1]]-x[p[1]]*y[p[0]]).fix() for p in pairs}
def section(x,y,z,u):
    left,right=wedge(x,y),wedge(z,u)
    return sum(l*h*R(i,j,k,o) for (i,j),l in left.items() for (k,o),h in right.items()).fix()
check(section(L,M,L,M))
# Psi2 only needed at epsilon=0, where Ricci correction vanishes and R=0.
p2=section(L,M,B,N)*S.S.Half
p1=section(L,N,L,M)-dot(L,M)*S.S.Half
p01=dot(L,M)*S.S.Half
p11=(dot(L,N)+dot(M,B)*S.S.Half)*S.Rational(1,4)
if any(p01.fix().v[i] for i in [0,2]):raise ArithmeticError('alignment')
b0,_,b2,_=p11.fix().v
print('background',p2.fix().v[0],b0,flush=True)
obs=(D(r,0,-I*C)*s**2*(p1-p2*p01*D(1/b0,0,-b2/b0**2)*S.Rational(3,2))).fix()
print('sqrt(2) times B',obs.v)
check(obs-D(0,-3*s**3*T/r,0,-3*I*s**2*T*C/r**2))
print('PASS symbolic ratio',S.factor(obs.v[3]/obs.v[1]))
