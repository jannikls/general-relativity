#!/usr/bin/env python3
"""Independent 4D first-jet checks in an off-axis chart regular in a.

Only the standard library is needed. No files are read or written. Rational
samples check the curvature and CKY equations with four independent formal
infinitesimals. The polynomial determinant test uses no sampling.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
import sys

if sys.flags.optimize:
    raise SystemExit("Run without -O so that verification assertions are active.")

I = range(4)
PAIRS = tuple(combinations(I, 2))


def sign(p):
    if len(set(p)) < 4:
        return 0
    return (-1)**sum(p[i] > p[j] for i, j in PAIRS)


def rank_identity():
    # Sparse polynomials represented by dicts of (M,a,h) exponents.
    one = {(0, 0, 0): 1}
    zero = {}
    M, a, h = ({t: 1} for t in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))

    def add(*terms):
        out = {}
        for term in terms:
            for t, c in term.items():
                out[t] = out.get(t, 0) + c
        return {t: c for t, c in out.items() if c}

    def mul(*factors):
        out = one
        for f in factors:
            if isinstance(f, int):
                f = {(0, 0, 0): f}
            out = add(*({tuple(x+y for x, y in zip(i, j)): s*t}
                        for i, s in out.items() for j, t in f.items()))
        return out

    def det(rows):
        return add(*(mul(sign(p), *(rows[i][p[i]] for i in I)) for p in permutations(I)))

    X = add(one, mul(h, a, a))
    XX = mul(X, X)
    rows = [[mul(s, 2), mul(s, 2, M, a), XX, zero] for s in (1, -1)]
    rows += [[mul(s, 4, h, a), mul(s, 2, M, add(mul(h, a, a), mul(-1))), zero, XX]
             for s in (1, -1)]
    assert det(rows) == mul(16, M, X, X, X, X, X)
    # Carter rows, including the displacement contribution to C.
    old = [[mul(s, 2, a), mul(s, 2, M, a, a, a), X, zero] for s in (1, -1)]
    old += [[mul(-8, h, a, a), add(mul(4, M, a, a, X), mul(-8, M, h, a, a, a, a)),
             zero, mul(-s, 2, a, XX)] for s in (1, -1)]
    assert det(old) == mul(-64, M, a, a, a, a, XX, XX)
    print("PASS exact polynomial determinants -64 M a^4 X^4 and +16 M X^5")


class D:
    """Q plus a square-zero ideal of dimension four, ordered dM, da, n, beta."""
    __slots__ = ("v", "d")

    def __init__(self, value=0, dot=(0, 0, 0, 0)):
        self.v, self.d = F(value), dot

    def __add__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        if not isinstance(y, D):
            return D(self.v+y, self.d)
        return D(self.v+y.v, tuple(x+z for x, z in zip(self.d, y.d)))

    __radd__ = __add__

    def __neg__(self):
        return D(-self.v, tuple(-x for x in self.d))

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        if not isinstance(y, D):
            return D(self.v*y, tuple(x*y for x in self.d))
        if self.iszero() or y.iszero():
            return ZERO
        return D(self.v*y.v, tuple(x*y.v+self.v*z for x, z in zip(self.d, y.d)))

    __rmul__ = __mul__

    def iszero(self):
        return not self.v and not any(self.d)

    def inv(self):
        return D(1/self.v, tuple(-x/(self.v*self.v) for x in self.d))

    def __truediv__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        return self * (y if isinstance(y, D) else D(y)).inv()

    def __rtruediv__(self, y):
        return self.inv() * y

    def __pow__(self, n):
        assert n >= 0
        return prod([self]*n, start=D(1))


ZERO = D()
DM, DA, NUT, BETA = (D(0, tuple(int(i == j) for j in I)) for i in I)


def check(z, *where):
    if not z.iszero():
        raise ArithmeticError((where, z.v, z.d))


class Jet:
    """Value, two first derivatives, then rr, ru and uu derivatives."""
    __slots__ = ("q",)

    def __init__(self, *values):
        self.q = tuple(v if isinstance(v, D) else D(v) for v in values)+(ZERO,)*(6-len(values))

    def __add__(self, y):
        if not isinstance(y, Jet):
            y = Jet(y)
        return Jet(*(x+z for x, z in zip(self.q, y.q)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-x for x in self.q))

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if not isinstance(y, Jet):
            return Jet(*(x*y for x in self.q))
        x, r, u, rr, ru, uu = self.q
        z, t, v, tt, tv, vv = y.q
        return Jet(x*z, x*t+r*z, x*v+u*z, x*tt+2*r*t+rr*z,
                   x*tv+r*v+u*t+ru*z, x*vv+2*u*v+uu*z)

    __rmul__ = __mul__

    def inv(self):
        x, r, u, rr, ru, uu = self.q
        w = x.inv()
        k = w*w
        l = 2*k*w
        return Jet(w, -k*r, -k*u, l*r*r-k*rr, l*r*u-k*ru, l*u*u-k*uu)

    def __truediv__(self, y):
        return self * (y if isinstance(y, Jet) else Jet(y)).inv()

    def __rtruediv__(self, y):
        return self.inv() * y


def curvature(M, a, h, radius, cosine):
    # Coordinates r,u,t,phi. No prior computations in a moving tetrad.
    # A constant angular recentering removes the 1/a from the NUT term.
    r, u = Jet(radius, 1), Jet(cosine, 0, 1)
    m, j = M+DM, a+DA
    X = 1+h*j*j
    d = (NUT + BETA*M*a)/X
    p = j*u+d
    A, S = r*r+j*j, r*r+p*p
    Q = A*(1-h*r*r)-2*m*r
    G = (1-u*u)*(1+h*j*j*u*u+2*(2*h*a*d-BETA*M)*u)
    W = 1+BETA*r*u
    T = -(j*(1-u*u)-2*d*u)/X
    Z = -A/X
    check((Z-j*T+S/X).q[0], "orbit coframe determinant")
    assert Q.q[0].v > 0 and G.q[0].v > 0
    g = [[Jet() for _ in I] for _ in I]
    g[0][0], g[1][1] = W*W*S/Q, W*W*S/G
    g[2][2] = W*W*(G*j*j-Q)/S
    g[2][3] = g[3][2] = W*W*(G*j*Z-Q*T)/S
    g[3][3] = W*W*(G*Z*Z-Q*T*T)/S

    def metric(i, j, *derivatives):
        if any(k >= 2 for k in derivatives):
            return ZERO
        return g[i][j].q[(0, 1, 3)[len(derivatives)]+sum(derivatives)]

    inv = [[ZERO for _ in I] for _ in I]
    inv[0][0], inv[1][1] = metric(0, 0).inv(), metric(1, 1).inv()
    det = metric(2, 2)*metric(3, 3)-metric(2, 3)**2
    inv[2][2], inv[3][3] = metric(3, 3)/det, metric(2, 2)/det
    inv[2][3] = inv[3][2] = -metric(2, 3)/det
    for i, k in product(I, repeat=2):
        check(sum(metric(i, l)*inv[l][k] for l in I)-int(i == k), "inverse", i, k)

    # Christoffels with first index lowered and raised.
    tri = tuple(product(I, repeat=3))
    low = {(i, j, k): (metric(i, j, k)+metric(i, k, j)-metric(j, k, i))/2 for i, j, k in tri}
    up = {(i, j, k): sum(inv[i][l]*low[l, j, k] for l in I) for i, j, k in tri}

    def R(i, j, k, l):
        diff = (metric(i, l, j, k)+metric(j, k, i, l)
                -metric(i, k, j, l)-metric(j, l, i, k))/2
        return diff + sum(low[t, i, l]*up[t, j, k]-low[t, i, k]*up[t, j, l] for t in I)

    E, Dp = {}, {}
    for i, k in product(I, repeat=2):
        E[i, k] = W*W*(int(i == 0)*(0, 0, 1, T)[k]-int(k == 0)*(0, 0, 1, T)[i])
        Dp[i, k] = W*W*(int(i == 1)*(0, 0, j, Z)[k]-int(k == 1)*(0, 0, j, Z)[i])
    # Compute CKY residuals directly with ordinary coordinate derivatives.
    def cov(A, i, j, k):
        return ((A[j, k].q[i+1] if i < 2 else ZERO)
                -sum(up[t, i, j]*A[t, k].q[0]+up[t, i, k]*A[j, t].q[0] for t in I))

    H = {key: W*(-r*E[key]+p*Dp[key]) for key in E}
    Fstar = {key: W*(p*E[key]+r*Dp[key]) for key in E}
    for A in (H, Fstar):
        deriv = {key: cov(A, *key) for key in tri}
        J = [sum(inv[i][j]*deriv[i, j, k] for i, j in product(I, repeat=2))/3 for k in I]
        for i, (k, l) in product(I, PAIRS):
            alt = (deriv[i, k, l]+deriv[k, l, i]+deriv[l, i, k])/3
            check(deriv[i, k, l]-alt-metric(i, k)*J[l]+metric(i, l)*J[k], "CKY", i, k, l)
        if A is Fstar:
            for i in I:
                check(sum(inv[i][k]*J[k] for k in I)+BETA*(0, 0, a, 1+h*a*a)[i], "dual current", i)

    for i, l in product(I, repeat=2):
        check(sum(inv[j][k]*R(j, i, k, l) for j, k in product(I, repeat=2))
              -3*h*metric(i, l), "Einstein", i, l)
    # Test the full Weyl decomposition in a non-diagonal coordinate chart.
    v, y, w, s = D(radius), p.q[0], W.q[0], S.q[0]
    C, T3 = v**3-3*v*y*y, 3*v*v*y-y**3
    wr = -(m*C+NUT*T3)/(s*w)**3
    wi = -(m*T3-NUT*C)/(s*w)**3
    for (i, j), (k, l) in product(PAIRS, repeat=2):
        unit = metric(i, k)*metric(j, l)-metric(i, l)*metric(j, k)
        e, f = E[i, j].q[0], Dp[i, j].q[0]
        e1, f1 = E[k, l].q[0], Dp[k, l].q[0]
        re = unit+3*(e*e1-f*f1)
        im = sign((i, j, k, l))*s*w**4/X-3*(e*f1+e1*f)
        check(R(i, j, k, l)-h*unit-wr*re+wi*im, "Riemann", i, j, k, l)


def corner(M, a, h, j, nu):
    # Four independent infinitesimals are now n,beta,U,V1.  Differentiate
    # the smooth orbit products before evaluating the horizon and pole.
    n, beta, U, V = DM, DA, NUT, BETA
    X = 1+h*a*a
    d = (n+M*a*beta)/X
    L = 4*h*a*d-2*beta*M
    r, u = Jet(j, 1), Jet(nu, 0, 1)
    A = r*r+a*a
    p = a*u+d
    S = r*r+p*p
    Q = A*(1-h*r*r)-2*M*r
    G = (1-u*u)*(1+h*a*a*u*u+L*u)
    t = U-(a*(1-u*u)-2*d*u)*(1+V)/X
    z = a*U-A*(1+V)/X
    transverse = (Q*t-G*z*a).q[1]
    flat = G.q[2]*(G*z*z-Q*t*t).q[2]/(4*S.q[0]**2)-1
    W = U+2*nu*d/X
    qprime = 2*j*(1-h*(2*j*j+a*a))-2*M
    check(transverse-qprime*W, "transverse", j, nu)
    check(flat-2*(V+nu*L/X)+2*a*X*W/(j*j+a*a), "flat", j, nu)
    assert transverse.d[2]*flat.d[3]-transverse.d[3]*flat.d[2] == 2*qprime != 0
    return transverse.d, flat.d, qprime


def sample(label, a, spin=None, other=None):
    assert (spin is None) != (other is None)
    if spin is not None:
        M = a/spin
        h = 1-2*M/(1+a*a)
        assert a/M == spin
        tag = f"a/M={spin}"
    else:
        t = other
        h = (t-a*a)/(t*(t*t+t+1+a*a))
        M = (1+a*a)*(1-h)/2
        tag = ("c=" if t > 1 else "x=")+str(t)

    def radial(r):
        return (r*r+a*a)*(1-h*r*r)-2*M*r

    def slope(r):
        return 2*r*(1-h*(2*r*r+a*a))-2*M

    assert M > 0 and h > 0 and radial(1) == 0 and slope(1) > 0
    if other is not None:
        assert radial(t) == 0 and slope(t) < 0
    horizons = (F(1), other) if other is not None and other > 1 else (F(1),)
    for j_n, j_s in product(horizons, repeat=2):
        north, flat_n, dn = corner(M, a, h, j_n, 1)
        south, flat_s, ds = corner(M, a, h, j_s, -1)
        rows = (north, south, flat_n, flat_s)
        det = sum(sign(p)*prod(rows[i][p[i]] for i in I) for p in permutations(I))
        assert det == 64*M*dn*ds/(1+h*a*a)**3 != 0
    r = F(10001, 10000)
    assert radial(r) > 0
    curvature(M, a, h, r, F(2, 5))
    print(f"PASS {label} {tag} a={a} M={M} h={h} r={r} u=2/5 corner-pairs={len(horizons)**2}")


if __name__ == "__main__":
    rank_identity()
    sample("slow", F(1, 20), spin=F(1, 10))
    sample("fast", F(7, 10), spin=F(99, 100))
    sample("ultraspinning", F(7, 10), spin=F(21, 20))
    sample("Nariai-side", F(1, 2), other=F(1001, 1000))
    sample("extremal-side", F(4, 5), other=F(999, 1000))
    sample("static", F(0), other=F(2))
    print("STATIONARY_CHECK PASS 6 exact 4D jets, each 48 CKY, 16 Ricci, 36 curvature rows")
