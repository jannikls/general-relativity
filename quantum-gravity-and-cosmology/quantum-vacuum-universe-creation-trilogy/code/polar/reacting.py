"""Exact checks for REACTING.md. Only integers and rational numbers are used."""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O")


class P(dict):
    """Integer polynomial in r,c. Keys are exponent pairs."""

    def __init__(self, value=0):
        if isinstance(value, int):
            value = {(0, 0): value}
        super().__init__((k, v) for k, v in value.items() if v)

    def __add__(self, other):
        acc = dict(self)
        for k, v in P(other).items():
            acc[k] = acc.get(k, 0) + v
        return P(acc)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        acc = {}
        right = P(other)
        for (i, j), v in self.items():
            for (p, q), w in right.items():
                k = (i+p, j+q)
                acc[k] = acc.get(k, 0) + v*w
        return P(acc)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = P(1)
        for _ in range(n):
            out = out*self
        return out

    def diff(self, k):
        if k == 1:
            return P({(i-1, j): i*v for (i, j), v in self.items() if i})
        if k == 2:
            return P({(i, j-1): j*v for (i, j), v in self.items() if j})
        return P()

    def axis(self):
        acc = {}
        for (i, _), v in self.items():
            acc[i, 0] = acc.get((i, 0), 0) + v
        return P(acc)


def kerr():
    # Coordinates u, r, c=cos(theta), varphi. Length unit M/10.
    I = range(4)
    r, c, m, a = P({(1, 0): 1}), P({(0, 1): 1}), 10, 9
    A, S, H = r*r+a*a, 1-c*c, r*r+(a*a)*c*c
    d = H*S
    w = 2*m*r
    # Covariant and contravariant metric numerators with denominator d.
    z = P()
    g = [[(w-H)*S, -d, z, -w*a*S*S],
         [-d, z, z, a*S*d],
         [z, z, H*H, z],
         [-w*a*S*S, a*S*d, z, A*S*d+w*a*a*S**3]]
    inv = [[a*a*S*S, -A*S, z, a*S],
           [-A*S, (A-w)*S, z, -a*S],
           [z, z, S*S, z],
           [a*S, -a*S, z, P(1)]]
    for i in I:
        for j in I:
            assert sum(g[i][k]*inv[k][j] for k in I) == (d*d if i == j else z)

    def deriv(p, order, k):
        return d*p.diff(k) - order*p*d.diff(k)

    @lru_cache(None)
    def dg(i, j, k):
        return deriv(g[i][j], 1, k)

    @lru_cache(None)
    def C(i, j, k):  # Christoffel * 2d^3
        return sum(inv[i][a]*(dg(a, j, k)+dg(a, k, j)-dg(j, k, a)) for a in I)

    @lru_cache(None)
    def curv(i, j, k, l):  # R^i{}_{jkl} * 4d^6
        if k == l:
            return P()
        q = deriv(C(i, j, l), 3, k) - deriv(C(i, j, k), 3, l)
        return 2*(d*d)*q + sum(C(i, k, s)*C(s, j, l) - C(i, l, s)*C(s, j, k) for s in I)

    for j in I:
        for l in I:
            assert not sum(curv(i, j, i, l) for i in I)
    print("Kerr vacuum and inverse verified polynomially (all 16 components each)")

    def pole(k, l):
        # g_{ui} R^i{}_{r k l}, denominator 4 d^7.
        p = sum(g[0][i]*curv(i, 1, k, l) for i in I)
        for _ in range(7):
            assert not p.axis()
            p = p.diff(2)
        return p.axis()

    denom = -4 * 128 * 5040  # 4*(-2)^7 * 7!
    q = m*r*(r*r-3*a*a)
    b = m*a*(3*r*r-a*a)
    assert pole(0, 1) == (-2*denom)*q*A**4
    mixed = pole(2, 3)
    assert mixed == (2*denom)*b*A**5 or mixed == (-2*denom)*b*A**5
    print("Axis |R_urur|, |R_urcφ|/A verified including removable singularities")

    # r/M in (0.55,0.58), a/M=.9, A/M^2 > 1 in physical units.
    lo, hi, spin = Q(55, 100), Q(58, 100), Q(9, 10)
    assert lo**2 + spin**2 > 1
    assert 2*hi*(hi**2+3*spin**2) < 4
    assert 2*spin*(3*hi**2+spin**2) < 4


def constants():
    M, N, eps = 10**38, 10**36, Q(1, 10**36)
    k, h = Q(1, 250), Q(1, 1000)
    d0, d1 = Q(435, 1000), Q(436, 1000)
    assert d0**2 < Q(19, 100) < d1**2
    Llo, Lhi = 2*(1-d1)*M/999, 2*(1-d0)*M/999
    assert Q(55, 100) < 1-d1-3*Lhi/M
    assert 1-d0+5*Lhi/M < Q(58, 100)
    z = k*Q(3, 10)**2
    assert 1/(1-z)**6 + z/(2*(1-z)**4) < Q(101, 100)
    bound = 4*Q(1, M**2) + Q(202, 100)*k/Llo**2
    assert N*bound < Q(65, 100)*eps
    print("Frame curvature N max|R_abcd| < 6.5e-37 for N=10^36")
    # atanh(x)/x lies between 1+x^2/3 and 1+x^2/(3*(1-x^2))
    w = h*h/k
    assert Q("0.25002") < h/k*(1+w/3)
    b = Q(1, 10**5)
    v = w/(1-h*b)**2
    assert b+h/(k*(1-h*b))*(1+v/(3*(1-v))) < Q("0.250031")
    assert (1-h*b)**2-w > Q(".9998")**2
    beta_hi = Q(196, 10**82)
    impulse_lo = k*(Q(1, 4)-b)
    assert impulse_lo-N*beta_hi/3 > Q(".00062099201136")
    assert impulse_lo-100*beta_hi/3 > Q(".00068417663936")
    assert eps*k*(1-b)**2/(N*beta_hi) > 200000
    assert k**2*(1-b)**2/(4*Lhi**2*beta_hi) > 15000
    assert k*(1-Q(3, 10))**2*eps > Q("250.98407")*N*beta_hi
    assert 4*eps*Llo**2/N > k
    print("Optical minimum in (0.250020,0.250031), both prefix budgets exceeded")
    print("A*eps > 200000 needed at t=1e-5 using beta < 1.96e-80")


if __name__ == "__main__":
    kerr()
    constants()
