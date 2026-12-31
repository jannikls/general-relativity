# exact rational forms of trial-state data with rho1=1+(8h+3)/(4c)
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
from sympy import *
c,h=symbols('c h',positive=True)
tau=h/c;K=2*h-h**2/c;rFirst=1+(8*h+3)/(4*c);R=2*c-h+rFirst;A=h+2/(2-tau)-rFirst/2;n=K+1
assert simplify(2*(c-A)+(K+4)/(2-tau)-R)==0
G=factor(together(A*(2*c-A)));ys=1-((c-A)*n-2*A)/(A*(2*c-A));b=factor(together(n/R-ys))
F=factor(together((K+2)*(K+3)-2*A*(K+1)+A*(2*c-A)*ys**2-5-3*K-K**2/c))

import json
def polys(ex):
 n,d=fraction(together(ex))
 f=lambda p:[(int(i),int(j),int(cc)) for (i,j),cc in Poly(expand(p),c,h).terms()]
 m=lcm([Rational(t).q for t in Poly(expand(n),c,h).coeffs()+Poly(expand(d),c,h).coeffs()])
 return f(n*m),f(d*m)
print(json.dumps([polys(ex) for ex in (b,F,G)]))
