"""Small rational polynomial subsolution, independent of the extremal Arb limit."""
import sympy as s
from math import comb
z=s.symbols('z')
co=[124398878150,-4334270642,-177895938,-8782559,-470022,-26347,-1522,-90,-5]
g=sum(s.Rational(c,10**11)*s.legendre(2*k,z) for k,c in enumerate(co))
assert co[0]-sum(abs(v) for v in co[1:])>10**11
def mul(f,k):return s.Poly(f,z)**k
B=mul(g,7)*s.Poly(s.diff((1-z*z)*s.diff(g,z),z)-g/4,z)+s.Poly(s.Rational(9,4)*(1-z*z),z)
n=B.degree()
bern=[sum(B.nth(j)*s.Rational(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
assert min(bern)>0
r2=sum(c/(j+1) for (j,),c in mul(g,4).terms())
assert 1/r2**2<s.Rational(17387,100000)
print('even residual polynomial degree',n,'min Bernstein coefficient',float(min(bern)))
print('R2 lower bound',r2,'y upper bound',float(1/r2**2))
