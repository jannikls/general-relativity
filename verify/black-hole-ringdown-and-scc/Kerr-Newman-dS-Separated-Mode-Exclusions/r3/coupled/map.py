"""Rebuild the two intertwining identities directly from the radial matrices, over Q."""
from fractions import Fraction as Q
from pathlib import Path
import re

base = Path(__file__).resolve().parents[2]
src = base / "r2" / "data" / "intertwiner.tsv"
r2 = base / "r2"
r3 = base / "r3"
zero = (0,)*7


class P(dict):
    def __init__(self, value=0):
        super().__init__(value if isinstance(value, dict) else {zero: Q(value)} if value else {})

    def __add__(self, other):
        result = P(self)
        for k, v in P(other).items():
            s = result.get(k, 0) + v
            if s:
                result[k] = s
            else:
                result.pop(k, None)
        return result

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        y = P(other)
        out = {}
        for i, a in self.items():
            for j, b in y.items():
                k = tuple(map(int.__add__, i, j))
                out[k] = out.get(k, 0) + a*b
        return P({k: v for k, v in out.items() if v})

    __rmul__ = __mul__

    def dr(self):
        return P({(k[0]-1, *k[1:]): k[0]*v for k, v in self.items() if k[0]})


def product(f, g):
    return [f[2*i]*g[j]+f[2*i+1]*g[2+j] for i in [0, 1] for j in [0, 1]]


def check(*matrices):
    for entries in zip(*matrices, strict=True):
        if sum(entries, P()):
            raise ArithmeticError("nonzero polynomial remainder")


r, E, u, v, w, z, lam = (P({tuple(int(i == j) for j in range(7)): 1}) for i in range(7))
L = E*(1+u)
t = 1+u-v*v
D = (r*r+E*u)*(L-t*r*r)+L*(1-2*v*r)
F = r*r-E
nu = v*r-1
T = Q(3, 2)*(v*(r*r+E)-2*r)
U = lam*F+v*E-r
R = [P(1), P(), nu, F]
J = L*F*w+(t*r*r+L*u)*z
N = [P(), P(), P(), P()]
terms = []
for line in src.read_text().splitlines()[1:]:
    j, degree, *xs, coeff = line.split()
    c = Q(coeff)
    k = tuple(map(int, [degree, *xs]))
    if k in N[int(j)]:
        raise ValueError("duplicate term")
    N[int(j)][k] = c
    if not k[0]:
        terms.append([int(j), *k[1:], c.numerator, c.denominator])
for program in [r2/"cert/connect.cpp", r3/"coupled/cert/branch.cpp"]:
    rows = [list(map(int, x.split(","))) for x in re.findall(r"\{(-?\d+(?:,-?\d+){8})\}", program.read_text())]
    if terms != rows:
        raise ValueError("the spin map table differs")
print(f"{sum(map(len,N))} full terms, {len(terms)} constant terms identical in R2 and R3")


def gauge(s):
    # D = L * radial quartic, F = r^2 - E.  The scaled pair obeys D F Y' = B Y.
    a = Q(1, 2)*D.dr()*F-3*r*D+s*(J*F+2*D*z)
    B = [a, L*(T-U-2*s*z*nu), -D*(T+U-2*s*z*nu), -a]
    # Check Y = R X / sqrt(F) gives D X' = A X in both signs.
    d = (L*(1+u)+Q(1, 2)*E*(u-1)*v*v)*r-Q(1, 2)*L*v-L*lam*nu+s*(L*F*w-(L*u+t*r*r)*z)
    b = L*(Q(1, 2)*(E*v+3*r*r*v-4*r)-lam*F-2*s*z*nu)
    c = Q(1, 2)*(-3*u*v*L+t*v*r*r-4*t*r)+lam*(L*u+t*r*r)-2*s*L*nu*w
    A = [d,b,c,-d]
    check(product(B, R), [D*(r*x-F*x.dr()) for x in R], [-F*x for x in product(R,A)])
    return A


pos, neg = gauge(1), gauge(-1)
print("Both charge-unit gauge identities verified coefficientwise")
for M, source, target in [(N,pos,neg), ([N[3],-N[1],-N[2],N[0]],neg,pos)]:
    check([D*x.dr()-D.dr()*x for x in M], product(M,source), [-x for x in product(target,M)])
print("Both spin transfer identities verified coefficientwise")
print("Trace zero implies (det(N/D))'=0. D(0) = E*(1+u)*(1+E*u).")
