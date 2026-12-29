"""Finite integer/rational Bernstein certificate. No floating point."""
if not __debug__: raise RuntimeError("remove -O")
from math import comb
import sympy as s
x,y,d,q,p,N=s.symbols('x y d q p N')
a=d*d*q
u=1+d*(4*d-2)-3*a+2*p/(d*q)*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+a*(6-4*d+d*d*(4-3*q))))
B=(3*(a+(1-a)*(2*p+(1-a)*q*N))-1)/4
R=s.cancel(B-d/(2*(3-2*d))+3*q*u/(3+13*q))
def bernstein(f):
    r=s.Poly(f,x,y)
    m,n=r.degree(x),r.degree(y)
    return [[sum(c*s.Rational(comb(i,k)*comb(j,l),comb(m,k)*comb(n,l))
             for (k,l),c in r.terms() if i>=k and j>=l) for j in range(n+1)] for i in range(m+1)]
def halves(t):
    l,r=[],[]
    while t:
        l.append(t[0]);r.append(t[-1])
        t=[(a+b)/2 for a,b in zip(t,t[1:])]
    return l,r[::-1]
def split(M):
    return [list(zip(*z)) for z in zip(*(halves(t) for t in M))]
def prove(M,k=0):
    if min(map(min,M))>=0 and max(map(max,M))>0:return 1
    assert k<30
    return sum(prove(t,k+1) for t in split(M))
if __name__=="__main__":
    d0=1-(x+y)/2
    P=s.Rational(1173,10000)
    for f in [R.subs({p:P,N:0}),R.subs({p:s.Rational(1,4),N:0}),R.diff(N)]:
        numer,denom=s.fraction(s.cancel(f.subs(q,(1-x)*(1-y)/d**2).subs(d,d0)))
        if denom.subs({x:0,y:0})<0:numer,denom=-numer,-denom
        print("denominator",s.factor(denom),"subboxes",prove(bernstein(numer)),prove(bernstein(denom)))
    print("a^2 <=",1-(P/(1-P))**2,s.N(s.sqrt(1-(P/(1-P))**2),16))
