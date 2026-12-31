"""Rational comparisons for the unbounded spin-2 ground-state angular sector."""
from fractions import Fraction as F
from math import factorial
if not __debug__:raise SystemExit("use ordinary Python")
# The alternating Kummer parameter is -9/10. After index 0 the terms
# in g are negative, after index 5 those in g'(10)-g(10)/2 are negative.
t=F(1);g=t;diff=-t/2
for i in range(1,21):
    t*=F(10*(i-1)-9,i*i)
    assert t<0
    g+=t;diff+=t*F(i-5,10)
assert g<0 and diff<0
print('Kummer upper bounds g and g_prime - g/2 at 10',float(g),float(diff))
# The midpoint error constant is <= .4732 using exp(3/2) below.
assert F(1,4)+1/sum(F(3,2)**i/factorial(i) for i in range(13))<F('.4732')
# delta<=1/80. Integrate the cubic lower and quadratic upper
# Taylor polynomials of (1-delta v/2)_+^4 against e^-v v^j.
# All inequalities below are evaluated by rational comparison.
for i in range(128):
    l,h=F(i,80*128),F(i+1,80*128)
    bot=1-2*h+3*l*l-3*h**3
    top=1-2*l+3*h*h
    u=(1-4*h+9*l*l-12*h**3)/top
    var=(2-12*l+36*h*h)/bot-u*u
    assert 0<bot<=top and 0<u<=1 and var>0
    # Lower estimate at v=10 is 1-delta, at v=2/delta is 4 delta.
    inner=(1-5*h)*F(14,5)-4
    assert inner<0 and 1-h>0
    gap=inner+3-(6-u)*h
    assert gap>F('1.5618')
    assert 5-var*h/gap>F('4.9907') and 6-u<F('5.0512')
    # L'=5c. Bound the square of the point error after normalization.
    mult=1+(7+12*h)/(2*gap)
    err2=h*((2*h/5)+F('.4732')*(2*h/5)**2)/2*var*mult**2
    # M0 <= 1 independently, use 1 - error for the amplitude.
    assert err2<F('.02005')**2 and (1-F('.02005'))**2>F('.9603')
print('128 closed delta cells including zero, Qhat [4.9907,5.0512], g/(2c) >= .9603')
print('UNBOUNDED_ANGULAR_OK')
