"""Integer interval cross-check of the south-axis bulk comparison.

The enclosing fixed-point iteration in offset coordinates and the integer
arithmetic use only integer operations. The independent partition is generated here.
"""

from math import isqrt


S = 10**42


class Box:
    """Enclose [lo/S, hi/S]. Python // rounds towards minus infinity."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        if self.lo > self.hi:
            raise ValueError("empty interval")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, b):
        return Box(self.lo + b.lo, self.hi + b.hi)

    def __sub__(self, b):
        return Box(self.lo - b.hi, self.hi - b.lo)

    def __mul__(self, b):
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Box(min(p)//S, -(-max(p)//S))

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Box(low//S, -(-max(self.lo**2, self.hi**2)//S))

    def __truediv__(self, b):
        # Every denominator here should be strictly positive on its whole box.
        if b.lo <= 0:
            raise ArithmeticError("denominator not separated from zero")
        p = b.hi if self.lo >= 0 else b.lo
        q = b.lo if self.hi >= 0 else b.hi
        return Box((self.lo*S)//p, -((-self.hi*S)//q))

    def root(self):
        if self.lo <= 0:
            raise ArithmeticError("nonpositive radicand")
        return Box(isqrt(self.lo*S), isqrt(self.hi*S-1)+1)

    def mid(self):
        if (self.lo+self.hi) % 2:
            raise ArithmeticError("inexact bisection")
        return (self.lo+self.hi)//2


ZERO, ONE, TWO = Box(0), Box(S), Box(2*S)
HALF, QUARTER = Box(S//2), Box(S//4)


class Diff:
    """Value, two parameter derivatives and one temporary center derivative."""

    __slots__ = ("v", "g")

    def __init__(self, v, g=(ZERO, ZERO, ZERO)):
        self.v = Box(v*S) if isinstance(v, int) else v
        self.g = g

    def __add__(self, b):
        b = constant(b)
        return Diff(self.v+b.v, tuple(u+v for u, v in zip(self.g, b.g)))

    __radd__ = __add__

    def __sub__(self, b):
        b = constant(b)
        return Diff(self.v-b.v, tuple(u-v for u, v in zip(self.g, b.g)))

    def __rsub__(self, b):
        return constant(b) - self

    def __mul__(self, b):
        b = constant(b)
        return Diff(self.v*b.v, tuple(u*b.v+self.v*v for u, v in zip(self.g, b.g)))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = constant(b)
        f = self.v/b.v
        return Diff(f, tuple((u-f*v)/b.v for u, v in zip(self.g, b.g)))

    def __rtruediv__(self, b):
        return constant(b) / self

    def square(self):
        return Diff(self.v.square(), tuple((self.v+self.v)*u for u in self.g))

    def root(self):
        r = self.v.root()
        return Diff(r, tuple(u/(r+r) for u in self.g))


def constant(b):
    return b if isinstance(b, Diff) else Diff(b)


def center(x, a, d, b):
    # w = y0 - 1/2 solves 2w = d (1/4-w²) L(1+d(1/2+w)).
    # Each intersection retains every possible interior critical point.
    w = Box(-S//2, S//2)
    for _ in range(16):
        r = ONE + d.v*(HALF+w)
        log_deriv = ONE/(r-x.v) + ONE/(r+b.v) - (r+r)/(r.square()+a.v.square())
        image = d.v*(QUARTER-w.square())*log_deriv/TWO
        w = Box(max(w.lo, image.lo), min(w.hi, image.hi))
    u = Diff(w, (ZERO, ZERO, ONE))
    r0 = 1+d*(u+HALF)
    L0 = 1/(r0-x)+1/(r0+b)-2*r0/(r0.square()+a.square())
    eq = 2*u - d*(Diff(QUARTER)-u.square())*L0
    px, py, pw = eq.g
    if not eq.v.lo <= 0 <= eq.v.hi or pw.lo*5 <= 9*S:
        raise ArithmeticError("implicit critical point")
    return Diff(w, (-px/pw, -py/pw, ZERO))


def south(x, a, d, y, N=400, q=Box(S//2**16), pair=None):
    vals = [Diff(p) for p in (x, a, d, y)]
    if pair is not None:
        vals[pair].g = (ONE, ZERO, ZERO)
        vals[pair+1].g = (ZERO, ONE, ZERO)
    x, a, d, y = vals
    b = 2+x+d
    a2 = a.square()
    h = 1/(1+x+x.square()+(1+d)*b+a2)
    w = center(x, a, d, b)
    t = w+HALF
    r0, r = 1+d*t, 1+d*y
    A0, A = r0.square()+a2, r.square()+a2
    K0, K = h*(r0-x)*(r0+b), h*(r-x)*(r+b)
    # e = E/d, U = J/d. Remove the common d² in the regular expression for Vt.
    e2 = (Diff(QUARTER)-w.square())*K0/A0
    E2 = d.square()*e2
    rad = h*((r+r0).square()+2*r0.square()+a2) + E2 - 1
    j = (rad/A).root()
    U = (y-t)*j
    jp = j*(1 + d*(y-t)*(h*(r+r0)/rad - r/A))
    tau = d*(1/(r0-x)+1/(r0+b)-2*r0/A0)
    beta = 1-2*y+tau*y*(1-y)
    # (1-beta²)/(y(1-y)) factors, including at the horizons.
    factor = (2-tau*(1-y))*(2+tau*y)
    vt = (1 + U.square()*A*factor/K)/(d*(e2.root()-beta*U))
    polar = (r*d*U - a*(1+h*a2-E2).root())/A
    return jp/2 + 2*polar + N*d.square()*(y-t).square()*j - vt*q


def anchor(interval, gradient):
    # Move a signed derivative to the minimizing endpoint. Otherwise bound
    # the mean-value remainder from the center with the full derivative box.
    if gradient.lo >= 0:
        return Box(interval.lo), ZERO
    if gradient.hi <= 0:
        return Box(interval.hi), ZERO
    m = Box(interval.mid())
    return m, (interval-m)*gradient


def certify():
    unit = S//1000
    X, A = Box(210*unit, 220*unit), Box(200*unit, 210*unit)
    x, a = Box(X.hi), Box(A.hi)
    witness = (x, a, Box(10*unit), Box(1634*S//10000))
    if south(*witness, q=Box(S//2**15)).v.hi >= 0:
        raise ArithmeticError("double time-weight mutation undetected")
    if south(*witness, N=-400).v.hi >= 0:
        raise ArithmeticError("negative space-weight mutation undetected")
    if south(*witness).v.hi*10**6 >= 2727*S:
        raise ArithmeticError("south-axis upper witness")
    old = south(x, a, Box(1744*S//100000), Box(-10*unit), N=120, q=Box(S//2**24)).v
    if old.lo <= 0 or old.hi*2477*10**5 >= 272*S:
        raise ArithmeticError("comparison with the old witness")

    def refine(d, y, depth=0):
        gd, gy, _ = south(x, a, d, y, pair=2).g
        dd, rd = anchor(d, gd)
        yy, ry = anchor(y, gy)
        b = south(x, a, dd, yy).v + rd + ry
        if b.lo*10**6 > 2725*S:
            return 1, b.lo
        if depth >= 18:
            raise ArithmeticError("south-axis refinement exhausted")
        if depth % 2:
            m = d.mid()
            l = refine(Box(d.lo, m), y, depth+1)
            r = refine(Box(m, d.hi), y, depth+1)
        else:
            m = y.mid()
            l = refine(d, Box(y.lo, m), depth+1)
            r = refine(d, Box(m, y.hi), depth+1)
        return l[0] + r[0], min(l[1], r[1])

    count, lower = 0, S
    for i in range(10):
        d = Box((10+2*i)*unit, (12+2*i)*unit)
        for j in range(12):
            y = Box((-10+85*j)*unit, (75+85*j)*unit)
            gx, ga, _ = south(X, A, d, y, pair=0).g
            if gx.hi >= 0 or ga.hi >= 0:
                raise ArithmeticError(f"unproved x,a monotonicity on {i},{j}")
            n, l = refine(d, y)
            count += n
            lower = min(l, lower)
    print(f"South integer check passed, {count} leaves, lower bound {lower}/10^42")


if __name__ == "__main__":
    certify()
