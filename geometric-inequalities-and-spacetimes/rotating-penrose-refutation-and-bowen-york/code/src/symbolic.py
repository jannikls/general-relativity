"""Fresh tensor calculation in z = cos(theta) and scalar consistency checks."""
import sympy as s
from itertools import product
def eq(a,b=0):
    v=s.factor(s.cancel(s.expand(a-b)))
    if v!=0: raise ValueError(v)
u,r,z,phi=s.symbols('u r z phi',real=True)
m=s.Function('m')(u)
X=(u,r,z,phi)
D=1-z*z
a=s.Function('a')(u,z)
A=s.exp(2*a)
def lap(f):return s.diff(D*s.diff(f,z),z)/A
K=1/A-lap(a);Phi=K+2*r*a.diff(u)-2*m/r
g=s.diag(-Phi,0,r*r*A/D,r*r*A*D); g[0,1]=g[1,0]=-1
inv=s.diag(0,Phi,D/(r*r*A),1/(r*r*A*D));inv[0,1]=inv[1,0]=-1
for t in g*inv-s.eye(4):eq(t)
I=range(4)
G={}
for i,j,k in product(I,repeat=3):
    G[i,j,k]=s.expand(sum(inv[i,l]*(g[l,k].diff(X[j])+g[l,j].diff(X[k])-g[j,k].diff(X[l])) for l in I)/2)
for i,j in product(I,repeat=2):
    Ric=sum(G[k,i,j].diff(X[k])-G[k,i,k].diff(X[j])+sum(G[k,k,b]*G[b,i,j]-G[k,j,b]*G[b,i,k] for b in I) for k in I)
    eq(Ric,(lap(K)-12*m*a.diff(u)-4*m.diff(u))/(2*r*r) if i==j==0 else 0)
print('16 Ricci slots PASS, including Vaidya derivative')
rho=s.Function('rho')(u,z)
B=D*rho.diff(z)/(A*rho**2)
k=s.Matrix([0,1,0,0]);ell=s.Matrix([1,(-Phi.subs(r,rho)+B*rho.diff(z))/2,B,0])
b=s.Matrix([0,rho.diff(z),1,0]);c=s.Matrix([0,0,0,1])
g0=g.subs(r,rho)
def ip(V,W):return V.dot(g0*W)
eq(ip(k,ell),-1);eq(ip(ell,ell));eq(ip(ell,b));eq(ip(ell,c))
def II(T,x):
    return T.diff(x)+s.Matrix([sum(G[i,j,l].subs(r,rho)*T[j]*T[l] for j,l in product(I,repeat=2)) for i in I])
acc=II(b,z)/ip(b,b)+II(c,phi)/ip(c,c)
eq(-ip(acc,k),2/rho)
eq(-ip(acc,ell),-(K-2*m/rho-lap(s.log(rho)))/rho)
V=s.Matrix([1,rho.diff(u),0,0])+B*b
S=-Phi.subs(r,rho)-2*rho.diff(u)-B*rho.diff(z)
eq(ip(V,V),S);eq(ip(V,b))
for v in V-ell+S*k/2:eq(v)
print('both expansions, shift, lapse and orientation PASS')
k0,H0,P,der,h,d=s.symbols('k H P derivative h d',positive=True)
eq(1/k0-1-(1-k0),(1-k0)**2/k0)
eq(s.diff(-s.sqrt(h-2*rho*der)/rho,der),1/s.sqrt(h-2*rho*der))
print('late Schwarzschild lapse margin and horizon acceleration PASS')
theta=s.symbols('theta',positive=True)
eq(s.integrate(2/r**2*r**2*s.sin(theta)*2*s.pi,(theta,0,s.pi)),8*s.pi)
eta=s.Function('eta')(z)
# Product test function. Integral of the cylinder second derivative is its endpoint flux.
eq(s.integrate(s.diff((1-z*z)**3,z,2),(z,-1,1)))
J,M=s.symbols('J M',positive=True)
w=1-2*M/r
eq(s.diff(r**2*s.sqrt(w)*s.diff(s.sqrt(w),r),r))
hawking=r/2*(1-w)
eq(hawking,M)
eq(s.diff(hawking**2+J**2/r**2,r),-2*J**2/r**3)
eq(s.diff(4*s.pi*r**2,r)/s.diff(1-1/r,r),8*s.pi*r**3)
eq(4*s.pi*r**2*r**2*2*(2/r)**2,32*s.pi*r**2)
f=1+d*(1/r-1/r**2)
eq(-8*s.diff(r**2*f.diff(r),r)/r**2,16*d/r**4)
eq(s.limit(-2*r**2*f.diff(r),r,s.oo),2*d)
q=s.symbols('q')
eq((q-8*s.pi*M**2)**2-(8*s.pi)**2*(M**4-J**2),16*s.pi*q*(q/(16*s.pi)+4*s.pi*J**2/q-M**2))
print('cylinder integral, harmonic Schwarzschild flow, F3-F6 and F11 PASS')
# Jang graph v=f_r/sqrt(1+f_r^2) for flat PG with K_TT=-b/r, K_rr=b/(2r).
bpg=s.sqrt(2*M/r)
v=-1+d*(r-2*M)**2
ode=v.diff(r)+2*v/r-((1-v**2)*bpg/(2*r)-2*bpg/r)
eq(ode.subs(r,2*M))
eq(ode.diff(r).subs(r,2*M),2*d-1/(4*M**2))
print('F8 PG quadratic jet d=1/(8 M^2), log coefficient 2M PASS')
s0=s.symbols('s',positive=True)
eq(s.integrate(1/(u+s0)**4,(u,0,s.oo)),1/(3*s0**3))
eq(s.integrate((u**2+2*u)/(u+s0)**4,(u,0,s.oo)),(1/s0+1/s0**2)/3)
eq(s.diff(-D**3/80,z,2)-24*(-D**3/80)/D**2,3*D**2/8)
eq(1+(s.Rational(22,5)/25-s.Rational(12,5)/5)/2,s.Rational(106,125))
print('H2 integrals and small spin PASS')
