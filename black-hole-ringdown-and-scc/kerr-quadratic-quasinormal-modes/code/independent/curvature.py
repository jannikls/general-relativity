"""Local vacuum ORG source. Differentiate a scalar expression graph in BL r, theta.
No dependency on existing GR programs or their polynomial data.
Inputs R and Rp are the *unstripped* +2 radial field and its r derivative.
Y,U are spin -2 harmonics at theta, pi-theta (derivatives wrt theta).
"""

import sys
from functools import cache
from itertools import product

from flint import acb

sys.setrecursionlimit(10000)


# Straight line program with total derivatives closed by the separated ODEs.
class Expr:
    def __init__(self, op, *args):
        self.op, self.args = op, args

    def __add__(a, b):
        return add(a, num(b))

    __radd__ = __add__

    def __neg__(a):
        return mul(neg, a)

    def __sub__(a, b):
        return a + -b

    def __rsub__(a, b):
        return -a + b

    def __mul__(a, b):
        return mul(a, num(b))

    __rmul__ = __mul__

    def __truediv__(a, b):
        return a * inv(num(b))

    def __rtruediv__(a, b):
        return inv(a) * b

    def __pow__(a, j):
        return one if j == 0 else (a ** (j // 2)) * (a ** (j - j // 2)) if j > 1 else a


@cache
def num(x):
    return x if isinstance(x, Expr) else Expr("const", x)


zero, one, neg = map(num, (0, 1, -1))


@cache
def add(a, b):
    if zero in (a, b):
        return a if b == zero else b
    if a == b:
        return 2 * a
    if a.op == b.op == "const":
        return num(a.args[0] + b.args[0])
    if a.op == "*" and a.args == (neg, b) or b.op == "*" and b.args == (neg, a):
        return zero
    return Expr("+", a, b)


@cache
def mul(a, b):
    if zero in (a, b):
        return zero
    if one in (a, b):
        return a if b == one else b
    if a.op == b.op == "const":
        return num(a.args[0] * b.args[0])
    return Expr("*", a, b)


@cache
def inv(a):
    return Expr("inv", a)


@cache
def d(f, k):
    if f.op == "const":
        return zero
    if f.op == "input":
        return deriv.get(f, (zero, zero))[k]
    a = f.args[0]
    if f.op == "inv":
        return -d(a, k) * f * f
    b = f.args[1]
    if f.op == "+":
        return d(a, k) + d(b, k)
    return d(a, k) * b + a * d(b, k)


names = "i a w E r x u R Rp Y Yt U Ut".split()
i, a, w, E, r, x, u, R, Rp, Y, Yt, U, Ut = [Expr("input", t) for t in names]
G, B = r + i * a * x, r - i * a * x
D = r * r - 2 * r + a * a
S = B * G
K = (r * r + a * a) * w - 2 * a
V = (K * K - 4 * i * (r - 1) * K) / D + 8 * i * w * r - (E - 4 + (a * w) ** 2 - 4 * a * w)
deriv = {
    r: (one, zero),
    x: (zero, -u),
    u: (zero, x),
    R: (Rp, zero),
    Rp: ((-(6 * (r - 1) * Rp + V * R) / D), zero),
}
for y, yt, e in [(Y, Yt, 1), (U, Ut, -1)]:
    deriv[y] = (zero, yt)
    deriv[yt] = (
        zero,
        -x / u * yt
        - ((a * w * x) ** 2 + 4 * e * a * w * x + E - 2 - ((2 - 2 * e * x) / u) ** 2) * y,
    )

# Frame vectors, dual one-forms, and Koszul formula. m and mbar scaled by sqrt(2).
I = range(4)
legs = [
    [(r * r + a * a) / D, one, zero, a / D],
    [(r * r + a * a) / (2 * S), -D / (2 * S), zero, a / (2 * S)],
    [i * a * u / G, zero, 1 / G, i / (G * u)],
    [-i * a * u / B, zero, 1 / B, -i / (B * u)],
]
dual = [
    [D / (2 * S), one / 2, zero, -a * u * u * D / (2 * S)],
    [one, -S / D, zero, -a * u * u],
    [i * a * u / (2 * B), zero, G / 2, -i * (r * r + a * a) * u / (2 * B)],
    [-i * a * u / (2 * G), zero, B / 2, i * (r * r + a * a) * u / (2 * G)],
]
met = [1, 1, -2, -2]


def leg(t, f, order):
    l = legs[t]
    return l[1] * d(f, 0) + l[2] * d(f, 1) + order * i * (2 * l[3] - w * l[0]) * f


@cache
def bracket(t, j, k):
    if t == j:
        return zero
    if t > j:
        return -bracket(j, t, k)
    return met[k] * sum(dual[k ^ 1][b] * (leg(t, legs[j][b], 0) - leg(j, legs[t][b], 0)) for b in I)


@cache
def conn(k, t, j):
    # component k of nabla_t e_j
    l = k ^ 1
    if l == j:
        return zero
    return (bracket(t, j, l) - bracket(j, l, t) + bracket(l, t, j)) / (2 * met[k])


def hertz(e):
    y, yt, g, b, j = (Y, Yt, G, B, 3) if e == 1 else (U, Ut, B, G, 2)
    op = (i * K + 4 * (r - 1)) / D
    dr = Rp + op * R
    dd = d(dr, 0) + op * dr
    ang = e * (2 / u - a * w * u)
    t = yt + (2 * x / u - ang) * y
    # Ma and Yang (33) in scaled components
    h00 = g * g * R * (d(t, 1) + (x / u - ang + 2 * e * i * a * u / g) * t) / 2
    h0j = -D * g * g / (2 * b) * (2 * a * a * u * x / S * dr * y + (dr - 2 * r * R / S) * t)
    hjj = D * D * g * g / (2 * b * b) * (dd - 2 * dr / g) * y
    return {(0, 0): h00, (0, j): h0j, (j, 0): h0j, (j, j): hjj}


def source(mirror, diagnostic=False):
    h = {}
    for e in mirror:
        for index, v in hertz(e).items():
            h[index] = h.get(index, zero) + v

    @cache
    def grad(t, j, k):
        return leg(t, h.get((j, k), zero), 1) - sum(
            conn(l, t, j) * h.get((l, k), zero) + conn(l, t, k) * h.get((j, l), zero) for l in I
        )

    @cache
    def C(k, t, j):
        l = k ^ 1
        if t > j:
            return C(k, j, t)
        return (grad(t, j, l) + grad(j, t, l) - grad(l, t, j)) / (2 * met[k])

    @cache
    def Q(k, t, j):
        return -sum(h.get((k ^ 1, l), zero) * C(l, t, j) for l in I) / met[k]

    @cache
    def cov(A, order, b, k, t, j):
        return leg(b, A(k, t, j), order) + sum(
            conn(k, b, l) * A(l, t, j) - conn(l, b, t) * A(k, l, j) - conn(l, b, j) * A(k, t, l)
            for l in I
        )

    def ric(t, j, order):
        A = C if order == 1 else Q
        div = sum(cov(A, order, k, k, j, t) - cov(A, order, j, k, k, t) for k in I)
        # Tr C = 0 by ORG tracelessness
        return (
            div
            if order == 1
            else div - sum(C(k, j, l) * C(l, k, t) for k, l in product(I, repeat=2))
        )

    if diagnostic:
        return [ric(t, j, 1) for t in I for j in range(t, 4)]
    nn, nm, mm = [ric(t, j, 2) for t, j in [(1, 1), (1, 3), (3, 3)]]
    # NP form of 2 S4. Angular derivatives and pi,alpha,beta,tau use sqrt(2).
    mu = -D / (2 * S * B)
    mub = -D / (2 * S * G)
    ga = mu + (r - 1) / (2 * S)
    gb = mub + (r - 1) / (2 * S)
    pi = i * a * u / (B * B)
    tb = i * a * u / S
    bb = x / (2 * u * B)
    al = pi - bb

    def delta(f):
        return leg(1, f, 2)

    def bar(f):
        return leg(3, f, 2)

    v = delta(nm) + (2 * ga + 2 * mub) * nm - bar(nn) - (2 * pi - tb) * nn
    t = bar(nm) + (2 * al - 2 * tb) * nm - delta(mm) - (2 * ga - 2 * gb + mub) * mm
    return [
        S
        * B**4
        * (bar(v) + (3 * al + bb + 4 * pi - tb) * v + delta(t) + (3 * ga - gb + 4 * mu + mub) * t)
        / 2
    ]


@cache
def compiler(diag=False):
    outs = source((1,), diag) + source((1, -1), diag)
    if diag:
        outs += source((-1,))
    body = []

    @cache
    def emit(f):
        if f.op == "input":
            return f.args[0]
        if f.op == "const":
            return "C(%s)" % f.args[0]
        args = list(map(emit, f.args))
        name = "s" + str(len(body))
        st = "1/" + args[0] if f.op == "inv" else f.op.join(args)
        body.append(" " + name + "=" + st)
        return name

    result = ",".join(map(emit, outs))
    code = "def F(" + ",".join(names) + "):\n" + "\n".join(body) + "\n return " + result
    scope = {"C": acb}
    exec(compile(code, "<ORG derivatives>", "exec"), scope)
    return scope["F"], len(body)


if __name__ == "__main__":
    import time

    from flint import ctx

    ctx.dps = 100
    args = list(map(acb, [1j, 0.7, 0.5 - 0.08j, 3, 3, 0.6, 0.8, 1, 2, 1, 2, 3, 4]))
    args[6] = (1 - args[5] ** 2).sqrt()
    for flag in [True, False]:
        f, n = compiler(flag)
        print(n, [v.str(4) for v in f(*args)])
        t = time.time()
        for j in range(50):
            f(*args)
        print((time.time() - t) / 50)
