"""Interval and exact rational checks for the unshifted unit-mass example."""
import sys
if sys.flags.optimize:
    raise SystemExit("Unoptimized Python required")
from fractions import Fraction as F
from flint import arb, ctx
ctx.prec=256
a=arb('0.6 +/- 0.2')
h=arb('0.0055 +/- 0.0045')
def Q(r):
    return (r*r+a*a)*(1-h*r*r)-2*r
assert Q(0)>0 and Q(1)<0 and Q(3)>0 and Q(3)-a*a>0
assert 3-9*h*(9+a*a)>2
# The last polynomial is decreasing in each of the positive variables.
gap=3-9*F(1,100)*(9+F(4,5)**2)
assert gap==F('2.1324')
assert arb('0.056').exp()>arb('1.05759')
print('PASS Arb interval root signs + - + and belt on full rectangle')
print('PASS exact minimum Q(3) - a^2 =',gap,'= 2.1324')
