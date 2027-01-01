if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from threshold import *
import sympy as S
d,p,t,u,X=S.symbols('d p t u X')
a=horner(dc,d); b=horner(tc,t**2)
disc=S.discriminant(F(d,p),p)
print('discriminant',S.factor(disc))
assert not S.cancel(disc/((d+4)*(7*d-16)*d**2*a)).free_symbols
r=S.Rational
def count(poly,x,lo,hi,n):
    v=S.Poly(poly,x).count_roots(lo,hi)
    print('Sturm',x,lo,hi,v)
    assert v==n
count(a,d,0,r(1,2),1)
count(a,d,r(217844,10**6),r(217845,10**6),1)
count(a,d,0,S.oo,2)
count(A(d),d,0,r(1,2),1)
count(A(d),d,r(217840,10**6),r(217841,10**6),1)
count(B(d),d,0,r(218,1000),0)
count(b,t,1,S.oo,1)
mr=lambda d,p:p*(4+d)*(3*p+2*d-1)/(9*d)
assert S.cancel(mr(D(t),pp(t))-mass(t)*(1-mass(t)))==0
print('k(t)',S.factor(K(D(t),pp(t))))
print('branch gap',S.factor(2*pp(t)-(1-2*D(t))/3))
assert S.rem(S.cancel(K(D(t),pp(t))).as_numer_denom()[0],b,t)==0
for point,n in [(r(217842,10**6),2),(r(1,4),0)]:
    count(F(point,p),p,0,(1-2*point)/3,n)
assert F(r(1,4),1)<0 and mr(r(1,4),1)>r(1,4)
D0=16*X/((3-X)*(1-3*X)); p0=(1-3*X)/((3-X)*(1-X))
assert S.cancel(mr(D0,p0)-r(1,4))==0
eq=-2048*X**3*(42*X**4-45*X**3+90*X**2-37*X-6)/(3*(X-3)**4*(3*X-1)**6)
assert S.cancel(K(D0,p0)-eq)==0
print('equal reduction PASS, limit',S.limit(eq/D0**3,X,0))
z=(1-2*d+S.sqrt((1-2*d)**2+108*d*u/(4+d)))/6
assert S.simplify(S.series(K(d,z),d,0,4).removeO()-d**3*(16+26*u-216*u**2)/27)==0
w=S.symbols('w',positive=True)
# rationalize the positive root before taking the wide limit
pw=(18*u/(4*w+1))*w/(S.sqrt((w-2)**2+108*w*w*u/(1+4*w))+2-w)
assert S.limit(K(1/w,pw)*w**6,w,0)==8*u/27
print('both asymptotic coefficients PASS')
