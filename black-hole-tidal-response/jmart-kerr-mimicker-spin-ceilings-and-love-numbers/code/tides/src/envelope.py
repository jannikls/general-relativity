"""Exact cross-checks of the continuous bounds in the matched branch."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from sympy import symbols, sqrt, diff, factor, simplify, limit, oo, Rational, Poly
a,b,h,p,M,B,u,z,L=symbols('a b h p M B u z L',positive=True)
def equality(name,x,y):
    err=factor(x-y)
    assert err==0 or simplify(err)==0,(name,err)
    print(name,'PASS')
m=L+sqrt(L*(L+1))
equality('mass log derivative',L*diff(m,L)/m,(1+sqrt(L/(L+1)))/2)
F=h/((b+h)*m.subs(L,a*(b+h))**2)
equality('spin derivative',diff(F,h)/F*h*(b+h),
         b-h*(1+sqrt(a*(b+h)/(1+a*(b+h)))))
equality('Love envelope derivative',diff(h/(b+h)**Rational(5,2),h)*(b+h)**Rational(7,2),b-3*h/2)
equality('charge envelope',5*B*h*(3+1/a)-5*B*(3*h+1/a+(h-1)/p),5*B*(h-1)*(p-a)/(p*a))
gap=(a+1+a*(1+u))**3-8*(a+1)*a**2*(1+u)
assert all(x>0 for x in Poly(gap,a,u).coeffs())
c=(2*z**2-1)/(2*sqrt(2)*z**2*(1+z))
s=(2*z**2-1)/(4*z**4*(1+z)**2)
equality('spin derivative numerator',diff(c,z)*2*sqrt(2)*z**3*(1+z)**2,-2*z**3+3*z+2)
equality('current derivative numerator',diff(s,z)*4*z**5*(1+z)**3,-8*z**3-4*z**2+6*z+4)
equality('spin limit',c.subs(z,1),sqrt(2)/8)
equality('current limit',s.subs(z,1),Rational(1,16))
n2=1/(2*(1-z**2))
A=2*n2-1
m0=2*n2*z*(1+z)
equality('edge root',m0**2,A*(2*m0+1))
equality('edge spin',c**2,n2*(n2-1)**2/(A*m0**2))
equality('edge current',s,2*n2*c**2/(n2-1))
R,X=symbols('R X')
poly=225*R*(R+X)-(1+15*R+5*X)**2
positive=Poly(poly.subs(R,X+u).subs(X,2+h),u,h)
assert all(x>0 for x in positive.coeffs())
print('full determinant gap',positive)
print('envelope PASS')
