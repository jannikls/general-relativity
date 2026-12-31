"""Warped circle calculation in (u,r,theta,phi) and independent scalar checks."""
import sympy as s
from itertools import product
def zero(e):
    v=s.factor(s.together(s.expand(e)))
    if v!=0: raise ValueError(v)
u,r,t=s.symbols('u r theta',positive=True)
a=s.Function('a')(u,t); m=s.Function('M')(u);f=s.Function('f')(u,t)
X=[u,r,t];g=s.exp(2*a)
def lap(x):return (x.diff(t,2)+s.cos(t)/s.sin(t)*x.diff(t))/g
K=1/g-lap(a);Phi=K+2*r*a.diff(u)-2*m/r
# The four-metric is h + B^2 dphi^2. Ric_AB=Ric(h)_AB-Hess_h(B)_AB/B.
h=s.Matrix([[-Phi,-1,0],[-1,0,0],[0,0,r*r*g]])
inv=s.Matrix([[0,-1,0],[-1,Phi,0],[0,0,1/(r*r*g)]])
assert h*inv==s.eye(3)
B=r*s.exp(a)*s.sin(t); I=range(3)
G={}
for k,i,j in product(I,repeat=3):
    G[k,i,j]=sum(inv[k,b]*(h[i,b].diff(X[j])+h[b,j].diff(X[i])-h[i,j].diff(X[b])) for b in I)/2
H=s.hessian(B,X)-s.Matrix(3,3,lambda i,j:sum(G[k,i,j]*B.diff(X[k]) for k in I))
zero((inv*H).trace())
for i,j in product(I,repeat=2):
    if i>j:continue
    Ric=sum(G[k,i,j].diff(X[k])-G[k,i,k].diff(X[j]) for k in I)
    Ric+=sum(G[k,k,b]*G[b,i,j]-G[k,j,b]*G[b,k,i] for b,k in product(I,repeat=2))
    zero(Ric-H[i,j]/B-((lap(K)-12*m*a.diff(u)-4*m.diff(u))/(2*r*r) if i==j==0 else 0))
print('warped circle Ricci PASS (mixed slots zero by reflection), vacuum and Vaidya')
cut=h.subs(r,f)
ft=f.diff(t);ftu=f.diff(u)
e=s.Matrix([0,ft,1]);k=s.Matrix([0,1,0]);b=ft/(f*f*g)
v=s.Matrix([1,ftu,0]);shift=-b*e;S=-Phi.subs(r,f)-2*ftu-b*ft
N=v-shift
def dot(x,y):return (x.T*cut*y)[0]
zero(dot(N,N)-S);zero(dot(N,e))
l=N+S*k/2
zero(dot(l,l));zero(dot(l,k)+1)
acc=e.diff(t)+s.Matrix([sum(G[c,i,j].subs(r,f)*e[i]*e[j] for i,j in product(I,repeat=2)) for c in I])
# Unit orbit acceleration = -grad(log B)
curv=acc/dot(e,e)-(inv*s.Matrix([B.diff(x)/B for x in X])).subs(r,f)
zero(-dot(k,curv)-2/f)
zero(-dot(l,curv)+(K-2*m/f-lap(s.log(f)))/f)
print('unit-orbit acceleration, expansions, null pair and Schur complement PASS')
kap,rho,d,dd,T,J,M=s.symbols('kappa rho d dd T J M',positive=True)
L=2*m*(1/kap-1)/(kap*rho**2)
S=T-2*rho*d
zero((2*L/s.sqrt(S)).diff(kap).subs(kap,1)*d+4*m*d/(rho**2*s.sqrt(S)))
zero(((L-S/(kap*rho))/s.sqrt(S)).diff(d).subs(kap,1)-1/s.sqrt(S))
zero(1/kap-1-(1-kap)-(1-kap)**2/kap)
# Check graph slope after Kruskal change and area tangent
U=s.symbols('U')
zero((-dd*s.exp(1+dd*U)).diff(U).subs(U,0)+s.E*dd**2)
zero(rho*rho-3+2/rho-(rho-1)**2*(rho+2)/rho)
print('both stability slopes, late margin, join slope and strict RT remainder PASS')
# F tests
z=s.symbols('z',real=True)
zero(s.integrate(2/r**2*2*s.pi*r*r,(z,-1,1))-8*s.pi)
w=1-2*M/r
zero(s.simplify(r*r*s.sqrt(w)*s.sqrt(w).diff(r)-M))
zero((((1-w)*r/2)**2+J**2/r**2).diff(r)+2*J**2/r**3)
zero((4*s.pi*r**2).diff(r)/(1-1/r).diff(r)-8*s.pi*r**3)
zero(4*s.pi*r**2*2*(2/r)**2/(1-1/r).diff(r)-32*s.pi*r**2)
p=1+d*(1/r-1/r**2)
zero(-8*(r*r*p.diff(r)).diff(r)/r**2-16*d/r**4)
v=-1+d*(r-2*M)**2
zero((v.diff(r)+2*v/r-s.sqrt(2*M/r)*((1-v*v)/2-2)/r).diff(r).subs(r,2*M)-2*d+1/(4*M**2))
A=s.symbols('A',positive=True)
zero((A-8*s.pi*M**2)**2-(8*s.pi)**2*(M**4-J**2)-16*s.pi*A*(A/(16*s.pi)+4*s.pi*J**2/A-M**2))
# F10: write a=gamma^2 v^2 and z=cos(angle from boost axis).
q=s.sqrt(1+A*z*z)
zero(s.diff(z/q,z)-1/q**3)
zero((1+A)/q-A*(1+A)*z*z/q**3-(1+A)/q**3)
print('F1 area, F3/4, F5, F6, F8, F10 flux, F11 PASS')
# Integrate H^2 factor; reduce the sixth moment test and verify coefficients.
zero(s.integrate(1/(r+T)**4,(r,0,s.oo))-1/(3*T**3))
zero(s.integrate((r*r+2*r)/(r+T)**4,(r,0,s.oo))-(1/T+1/T**2)/3)
zero(t**6-1-s.Rational(3,2)*(t**4-1)-(t*t-1)**2*(t*t+s.Rational(1,2)))
P=(3*z*z-1)/2
zero(s.diff((1-z*z)*P.diff(z),z)+6*P)
zero(s.Rational(9,4)-(1-z*z)*P.diff(z)**2-9*(z*z-s.Rational(1,2))**2)
Q=1-z*z
zero(Q*(3+2*d*z*T)**2+4*d**2*Q*(1-T**2)-(9*Q+12*d*z*Q*T+4*d**2*(Q-(Q*T)**2)))
print('hyperbolic integrals, sixth remainder, quadrupole, 3D twist source PASS')
for D in [30,100,1000]:
    x=s.Rational(29,20)**2
    R=s.sqrt(x/(x+(s.Rational(D,5)**2)/(4*x)))
    print('orbital',D,R.evalf(18),s.ceiling(10**6*R)/10**6)
