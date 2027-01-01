if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Directed rational endpoints. No FLINT, floating-point, or interpolated maxima in decisions."""
from fractions import Fraction as Q
from math import isqrt
import sympy as sp
def check(b,*details):
    if not b: raise ValueError(details)
def root(x,up=0):
    n=10**22
    check(x>=0)
    return Q(isqrt(int(x*n*n))+up,n)
def rt(x):return root(x,1)
d=Q(1,200);a=d*Q(107,100);b=1-a*a-d*d;q=root(b)
def s(l):return root(9+4*b*(l-1)*(l+2))
def coarse(l):
    return [a*((1+a)*s(l)+n)/(s(l)-k) for n,k in [(49,5),(38,3)]]
check(s(3)>Q('6.999') and max(coarse(4))<Q('.078'))
print('coarse 3 / suffix >=4',*map(float,coarse(3)+coarse(4)))
# Independent enclosure: bound product by multiplying upper factor endpoints.
# Use true constant plus sine coefficients, piecewise maximum for t(1-t).
N=8192
real=[0,0];vertical=[0,0,0]
S=s(3)
for j in range(N):
    l,u=Q(j,N),Q(j+1,N)
    h=S+3-8*u; k=(S-3+4*b*l)/4
    hmin=min(h,S-3+8*b*l); kmin=min(k,(S+3-4*u)/4)
    check(hmin>0 and kmin>0)
    mu_hi=(10-8*b*l)*(1+u)/b
    W=u*(rt(mu_hi)+3*a*u)
    def loss(R,c,w):
        t=w+3*c*R
        return a*c*c*max((2*t+40*R**2+3*R)/hmin,(t/(2*q)+5*R**2+3*R)/kmin)
    value=loss(u,1,W)
    if value>real[0]:real=[value,j]
    z=min(max(l,Q(1,2)),u)
    ph=3*rt(z*(1-z)+d*d*u*u)+1
    eps=loss(rt(u),1+a,Q(1,2))
    check(eps<1)
    ratio=ph/((1-eps)*root(h*k))
    if ratio>vertical[0]:vertical[:2]=[ratio,j]
    vertical[2]=max(eps,vertical[2])
print('cells',N,'real',float(real[0]),real[1],'vertical',float(vertical[0]),vertical[1],'max loss',float(vertical[2]))
check(real[0]<Q('.142') and vertical[0]<Q('.922'))
# Dipole bound uses |omega|/t <= 2a+sqrt(5), since quadrupole always present.
w=2*a+rt(5)
check(4+(9-s(2))**2/(32*b)<5)
low=[Q(107,100)*(Q(1,30)+d)*(2*w+49)/(s(2)+3),a*(2*w+49)/(s(2)-3),a*(2*w+49)/(8*b),4*a*((w+3)/(2*q)+8)/(s(2)-3)]
print('low labels',*map(float,low))
check(max(low)<Q('.275'))
# Pure algebra on the normalized frame and finite compression.
z,c,p,b=sp.symbols('z c p b',nonzero=True,real=True)
C=sp.Matrix([[-3,c],[c,3]])
T=sp.Matrix([[c,3],[3,-c]])
V=sp.Matrix([[c,6-8*p],[8*p,-c]])
U=sp.Matrix([[c,6-4*p],[4*p,-c]])
check((V*T-T*T-(8*p-3)*C).expand()==sp.zeros(2))
check((T*U-T*T-(3-4*p)*C).expand()==sp.zeros(2))
check(sp.expand((z-3+8*p)*(z+3-4*p)-(z+3-8*p)*(z-3+4*p))==8*z*p)
for case,m,charge in [(0,1,Q(1,2)),(1,2,Q(1,20))]:
    d=root(1-Q('.36')-charge**2);rm=1-d
    print(case,'old/rminus',float(Q('.55')*d/rm),'cap/rminus',.45)
    if case:check((Q('.55')*d)**2>rm**2+Q('.09'))
    else:check(Q('.60')*(d+Q(1,10**22))<rm-Q(1,10**22))
    for L in range(3,29):
        k=L+1; A=Q(k*k-m*m,k*k*(4*k*k-1))
        check(A*(k*k-1+(k+1)*(k+2))==Q((k*k-m*m)*(k+1),k*k*(2*k-1)))
        check(A*(k*k-4+(k-1)*(k-2))==Q((k*k-m*m)*(k-2),k*k*(2*k-1)))
# Special-case adjoint estimates in maximum of spin-block norms.
r=Q(199); v=Q('.6'); b=Q('.25')
R=1/(r-v); J=r*R**2
V=rt(108)+v*(Q('.5')+3*R)+max(6+4*b*(R+J),4*J+2*R)
U=rt(108)+v*(Q('.5')+3*R)+max(6+4*b*(2*R+J),2*J+R)
inv=1/(1-2/r-Q('.61')/r**2)
vals=[3*v*r*R,V,U*inv,(4+5/r)*inv+3*(r*R+1)]
print('infinity A*eta^2,V,C*eta^2,Derror*eta',*map(float,vals))
check(all(z<limit for z,limit in zip(vals,[2,20,21,11])))
x=3/r;P=x/(1-v*x);J=x/(1-v*x)**2
check(P<Q('.016') and J<Q('.016'))
print('residual multiplier',float(178*x+3*(P+x)+20*x*x+180*x*Q('1.04')+20+Q('1.1')+3*Q('1.04')*(P+x)))
print('PASS')
