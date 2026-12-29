"""Simultaneous null-ray solve, then rational sign check. No project imports."""
from fractions import Fraction as F
from math import isqrt,prod
from itertools import combinations
from mpmath import mp
mp.dps=120
b=F(63,64)
roots=(b,1,3,-4-b)
H=-sum(x*y for x,y in combinations(roots,2))
def f(r,n=0):
    return -(2 if n==2 else 1)*sum(prod(r-x for x in rem) for rem in combinations(roots,4-n))
def equations(r,a,p):
    # p = Xi L_z / E - a in event time
    D,dr,drr=[f(r,i)/(H+a*a) for i in range(3)]
    P=r*r-a*p
    K=mp.mpf(str(abs(f(b,1))))/(2*(H+a*a)*(b*b+a*a))
    T=(r*r+a*a)*P/D+a*p
    return P*P-D*p*p, 4*r*P-dr*p*p, 4*r*r+2*P-drr*p*p/2-(K*T)**2
r,a,p=mp.findroot(equations,('1.01','.43','2.3'),tol=mp.mpf('1e-107'))
for n,x in zip(('radius','spin','reduced impact'),(r,a,p)):print(n,mp.nstr(x,105))
print('max residual',mp.nstr(max(map(abs,equations(r,a,p))),6))
print('kappa_inner',mp.nstr(mp.mpf(str(abs(f(b,1))))/(2*(H+a*a)*(b*b+a*a)),50))
print('coordinate frequency',mp.nstr((1+a*a/(H+a*a))/(a+p),50))
# A=a² satisfies A(H+A)= (r²-P)² f/P². Use integer square roots and
# opposite signs of lambda²-kappa². T increases and k decreases in A.
def radical(x):
    assert x>0
    m=10**128
    j=isqrt((x.numerator*m*m)//x.denominator)
    assert F(j*j,m*m)<=x<F((j+1)**2,m*m)
    return F(j,m),F(j+1,m)
def check(x):
    val,dv,dd=[f(x,i) for i in range(3)]
    P=4*x*val/dv
    assert 0<P<x*x and val>0 and dv>0
    w0,w1=[(v-H)/2 for v in radical(H**2+4*(x*x-P)**2*val/P**2)]
    num=4*x*x+2*P-dd*P**2/(2*val)
    assert num>0 and w0>0
    def T(w):return (x*x+w)*P*(H+w)/val+x*x-P
    def k(w):return abs(f(b,1))/(2*(H+w)*(b*b+w))
    diff=(num/T(w1)**2-k(w0)**2,num/T(w0)**2-k(w1)**2)
    assert diff[0]<=diff[1]
    return (1 if diff[0]>0 else -1 if diff[1]<0 else 0),w0,w1
R=10**96
lo=F(int(mp.floor(r*R)),R)
hi=lo+F(1,R)
L,U=check(lo),check(hi)
assert L[0]==-1 and U[0]==1
# Decreasing spin on this entire box by 2 n' f - n f' < 0, n=x f'-4f.
def bracket(n):
    terms=[]
    for rem in combinations(roots,4-n):
        x=y=F(1)
        for k in rem:
            z=[i*(j-k) for i in (x,y) for j in (lo,hi)]
            x,y=min(z),max(z)
        terms.append((x,y))
    m=2 if n==2 else 1
    return -m*sum(t[1] for t in terms),-m*sum(t[0] for t in terms)
f0,f1=bracket(0)
d0,d1=bracket(1)
dd0,dd1=bracket(2)
n0=lo*d0-4*f1
assert min(f0,d0,dd0,n0)>0 and 2*max(0,hi*dd1-3*d0)*f1<n0*d0
print('radius sign bracket denominator 10^96',int(lo*R),int(hi*R),'signs',L[0],U[0])
def display(x,d):return str(int(x*10**d)).zfill(d)
for places in (90,68):
    lower,upper=radical(U[1])[0],radical(L[2])[1]
    assert display(lower,places)==display(upper,places)
    print('spin strict lower 0.'+display(lower,places),'width 1e-'+str(places))
