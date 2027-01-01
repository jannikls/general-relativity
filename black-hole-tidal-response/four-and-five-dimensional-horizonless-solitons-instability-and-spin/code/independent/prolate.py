"""Fractional orbit components relative to the flat prolate metric."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sympy as sp
r,x,p,a=sp.symbols('r x p a',real=True)
d=p**2-1
G=r**2-1+p**2*(1-x**2)
H=r**2-p**2*x**2
ratios=[G*(r**2-p**2)/(H*(r**2-1)),G/H,(r**2-1)/(r**2-p**2)]
coefs=[sp.factor(sp.limit((q-1)*r**2,r,sp.oo)) for q in ratios]
assert all(sp.limit(q,r,sp.oo)==1 for q in ratios)
assert [sp.expand(q) for q in coefs]==[0,d,d]
print('radial, polar, azimuthal',coefs)
# R=s+a/s multiplies the radial and tangential metric factors differently.
z=sp.solve(coefs[0]-2*a-coefs[1]-2*a,a)[0]
assert sp.simplify(z+d/4)==0
print('isotropic shift coefficient',z)
print('common fractional coefficient',sp.simplify(-2*z))
for q in [coefs[0]-2*z,coefs[1]+2*z,coefs[2]+2*z]:
    assert sp.simplify(q-d/2)==0
print('PASS')
