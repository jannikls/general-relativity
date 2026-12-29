"""Small rational interval checks independent of a floating-point library.

Outward rounding uses integer division at 132 decimal places. For the constants,
use alternating Taylor bounds, the atanh series and the harmonic-number
expansion with a signed remainder. All arguments here are real.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt

SCALE = 10**132


def down(x):
    return F((x * SCALE).__floor__(), SCALE)


def up(x):
    return -down(-x)


class Box:
    def __init__(self, lo, hi=None):
        self.lo = down(F(lo))
        self.hi = up(F(lo if hi is None else hi))
        if self.lo > self.hi:
            raise ValueError("Reversed interval")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, x):
        x = boxed(x)
        return Box(self.lo + x.lo, self.hi + x.hi)

    def __sub__(self, x):
        return self + (-boxed(x))

    def __rsub__(self, x):
        return boxed(x) + (-self)

    def __mul__(self, x):
        x = boxed(x)
        bounds = [a*b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return Box(min(bounds), max(bounds))

    def __truediv__(self, x):
        x = boxed(x)
        if x.lo <= 0 <= x.hi:
            raise ZeroDivisionError("A divisor encloses zero")
        return self * Box(1/x.hi, 1/x.lo)

    def __rtruediv__(self, x):
        return boxed(x) / self

    __radd__ = __add__
    __rmul__ = __mul__

    def includes(self, x):
        x = boxed(x)
        return self.lo <= x.lo and self.hi >= x.hi

    def inflate(self, radius):
        if radius < 0:
            raise ValueError("Negative inflation")
        return Box(self.lo - radius, self.hi + radius)


def boxed(n):
    return n if isinstance(n, Box) else Box(n)


def root(n):
    a = isqrt(n*SCALE*SCALE)
    return Box(F(a, SCALE), F(a+1, SCALE))


def pi_interval():
    def atan_inv(a, n):
        s = sum(F((-1)**j, (2*j+1)*a**(2*j+1)) for j in range(n))
        return Box(s).inflate(F(1, (2*n+1)*a**(2*n+1)))
    return 16*atan_inv(5, 96) - 4*atan_inv(239, 30)


def log_unit(x):
    # For 1 <= x <= 2 the positive series has ratio below 1/9.
    x = boxed(x)
    if x.lo < 1 or x.hi > 2:
        raise ValueError("log argument out of range")
    y = (x - 1)/(x + 1)
    y2 = y*y
    s = Box(0)
    n = 140
    for j in reversed(range(n)):
        s = F(1, 2*j+1) + s*y2
    tail = F(2*9, 8*(2*n+1)*3**(2*n+1))
    return 2*y*s + Box(0, tail)


def euler_interval(log_two):
    # For H_n - log(n) - 1/(2n) the correction to obtain gamma is
    # sum B_(2j)/(2j n^(2j)). The remainder is bounded by the next term:
    # in the Binet integral 2t/((t^2+n^2)(exp(2*pi*t)-1)), expand just
    # the denominator t^2+n^2 geometrically and retain its signed remainder.
    n, m = 256, 48
    b = [F(1)]
    for k in range(1, 2*m+1):
        b.append(-sum(comb(k+1, j)*b[j] for j in range(k))/(k+1))
    s = sum(F(1, j) for j in range(1, n+1)) - F(1, 2*n)
    s += sum(b[2*j]/(2*j*n**(2*j)) for j in range(1, m))
    return (s - 8*log_two).inflate(abs(b[2*m])/(2*m*n**(2*m)))


def bessel_intervals(pi, k):
    # J0, J1/(k/2), Struve H0/(2k/pi), H1/(2k^2/(3pi)) and integral/k.
    # From the second index onward the absolute ratios decrease below one.
    def series(ratio):
        term, total = F(1), F(0)
        for j in range(64):
            total += term
            term *= ratio(j)
        if not abs(ratio(64)) < 1:
            raise ArithmeticError("Series ratio")
        return Box(total).inflate(abs(term))
    j0 = series(lambda j: F(-2, (j+1)**2))
    j1 = k/2*series(lambda j: F(-2, (j+1)*(j+2)))
    h0 = 2*k/pi*series(lambda j: F(-8, (2*j+3)**2))
    h1 = 16/(3*pi)*series(lambda j: F(-8, (2*j+3)*(2*j+5)))
    integ = k*series(lambda j: F(-2*(2*j+1), (j+1)**2*(2*j+3)))
    kb = 10*j0 - 2*k*j1 + 6*integ/k
    ks = 16*j0 - 2*k*j1 + 3*pi*(j1*h0 - j0*h1)
    return dict(J0=j0, J1=j1, H0=h0, H1=h1, integral=integ,
                K_Bessel=kb, K_Struve=ks)


def term_bound(j):
    return F(128*(j+1)*8**j, factorial(2*j+3))


def moment(j):
    def even(n):
        return F(comb(2*n, n), 4**n)

    def angular(n):
        if n > 2*j+1:
            return F(0)
        return F(comb(2*j+1, (2*j+1-n)//2), 2**(2*j+1))

    a = angular(1)/4 - angular(5)/8 + angular(3)/8
    if a != -2*even(j+3) + 3*even(j+2) - 3*even(j+1)/4 or abs(a) > F(1, 2):
        raise ArithmeticError("Cosine moment")
    return (-1)**(j+1)*a*term_bound(j)
