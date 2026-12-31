"""Twelve smooth compact-support-in-log-x tests. Floating diagnostic."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
import sympy as s
x,c,q,k,nu,E,w=s.symbols('x c q k nu E w',positive=True)
D=1-q; T=D*x+2; y=x+2; R=k*D*x*x+2*(1+D)*x+4
def ds(t):return x*s.diff(t,x)/s.sqrt(R)
Z=(x-c)/(x+c)
G=q*(1-k)/(2+D*(x-c)*Z)
f=Z*(1+2*Z/5)*(1+q*(1-k)/2-G);h=f*ds(G)
N=(y*y*R)**s.Rational(1,4)
e=8/(3+s.sqrt(9+16*q))
p=(2*D*D*x**3+7*D*x*x+(3-D)**2*x-4*D)/(y*T*T)
V=(E+2+nu*s.sqrt(q)*(e-2/T)-q*e/T+p)*x/(y*R)+ds(ds(N))/N
I=-f*ds(V)-ds(ds(ds(f)))/2+h*(V-w*w)-ds(ds(h))/2
calc=s.lambdify((x,c,q,k,nu,E,w),(f,ds(f)+h,2*ds(f)+h,V,I,R,x*s.diff(R,x)),modules='numpy',cse=True)
rng=np.random.default_rng(314159)
r,weights=roots_legendre(320)
length=5.
t=r*length
errors=[]
for j in range(12):
    q,k=rng.uniform(.01,.99,2);D=1-q
    c=brentq(lambda y:(1+D+k*D*(1+y))*y*y-4,1,2)
    w=rng.uniform(-3,3);E=rng.uniform(0,20)
    n0=(3+8*q/(3+np.sqrt(9+16*q)))/2
    nu=(-1)**j*np.sqrt((n0*n0+q*(E+4*q*(1-k)*w*w/D))/q)
    f,g,kin,V,I,R,Rprime=calc(np.exp(t),c,q,k,nu,E,w)
    a=1j*rng.uniform(-4,4)
    h0=(1-r*r)**3;h1=-6*r*(1-r*r)**2/length;h2=(-6*(1-r*r)**2+24*r*r*(1-r*r))/length**2
    u=h0*np.exp(a*t);us=(h1+a*h0)*np.exp(a*t)/np.sqrt(R)
    uss=(h2+2*a*h1+a*a*h0)*np.exp(a*t)/R-Rprime*us/(2*R**1.5)
    H=uss+(w*w-V)*u
    L=length*np.dot(weights*np.sqrt(R),kin*abs(us)**2+I*abs(u)**2)
    S=-length*np.dot(weights*np.sqrt(R),(H*np.conj(2*f*us+g*u)).real)
    errors.append(abs(L-S)/(1+abs(L)))
    print(j,L,S,errors[-1])
print('max normalized mismatch',max(errors))
assert max(errors)<1e-11
