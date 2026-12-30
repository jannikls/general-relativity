"""Independent high-precision Taylor-series solver for the DSZ fixed-function ODE
(arXiv:1504.07656 eq. (3.24), alpha=-1/2, beta=1/6), written from the paper only.

Units: h = pi^2 phi, p = h', q = h'', z = h'''.  Cleared ODE (valid wherever the
divided form is, and also through isolated zeros of S):
    E := k T z - T (l p + m q) + (L T - U) S = 0
T = 3h + (3 + r/2) p ; S = 2h + (3 - 5r/2) p + D q ; D = 9(r-2)^2/4
f = 5(r+3)(63+27r-r^2)/1728 ; g = 5r(r+3)(6-r)(2r+3)/1728
l = (21+r)/192 ; m = (756-312r-41r^2)/1536 ; k = r(r-6)(13r-18)/768
L = 4h - 2 r p ; U = f p - g q
"""
import mpmath as mp
from fractions import Fraction as Fr

A_SING = Fr(18, 13)

# exact polynomial coefficients (low -> high) in r
def _pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out

def _pscale(a, c):
    return [x * c for x in a]

RADIAL = [Fr(0), Fr(1)]
POLY = {
    'f': _pscale(_pmul([Fr(3), Fr(1)], [Fr(63), Fr(27), Fr(-1)]), Fr(5, 1728)),
    'g': _pscale(_pmul(_pmul(_pmul(RADIAL, [Fr(3), Fr(1)]), [Fr(6), Fr(-1)]), [Fr(3), Fr(2)]), Fr(5, 1728)),
    'l': [Fr(21, 192), Fr(1, 192)],
    'm': [Fr(756, 1536), Fr(-312, 1536), Fr(-41, 1536)],
    'k': _pscale(_pmul(_pmul(RADIAL, [Fr(-6), Fr(1)]), [Fr(-18), Fr(13)]), Fr(1, 768)),
    'D': [Fr(9), Fr(-9), Fr(9, 4)],
    'cT': [Fr(3), Fr(1, 2)],          # coefficient of p in T
    'cS': [Fr(3), Fr(-5, 2)],         # coefficient of p in S
    'r': [Fr(0), Fr(1)],
}

def _shift(poly, r0):
    """coefficients of poly(r0 + s) in s (mp numbers)."""
    c = [mp.mpf(x.numerator) / x.denominator for x in poly]
    n = len(c)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            c[j] += r0 * c[j + 1]
    return c

def _peval(poly, r):
    v = mp.mpf(0)
    for x in reversed(poly):
        v = v * r + mp.mpf(x.numerator) / x.denominator
    return v

def coeffs_at(r):
    return {k: _peval(v, r) for k, v in POLY.items()}

# ---------- pointwise quantities ----------
def quantities(r, h, p, q):
    c = coeffs_at(r)
    T = 3 * h + c['cT'] * p
    S = 2 * h + c['cS'] * p + c['D'] * q
    L = 4 * h - 2 * r * p
    U = c['f'] * p - c['g'] * q
    W1 = c['l'] * p + c['m'] * q
    return dict(T=T, S=S, L=L, U=U, W1=W1, k=c['k'], c=c)

def Nfun(r, h, p, q):
    Q = quantities(r, h, p, q)
    return Q['W1'] - (Q['L'] - Q['U'] / Q['T']) * Q['S']

def zfun(r, h, p, q):
    """normal form z = N/k (regular points)."""
    Q = quantities(r, h, p, q)
    return (Q['T'] * Q['W1'] - (Q['L'] * Q['T'] - Q['U']) * Q['S']) / (Q['k'] * Q['T'])

def N_q(r, h, p, q):
    Q = quantities(r, h, p, q)
    c = Q['c']
    return c['m'] - (Q['L'] - Q['U'] / Q['T']) * c['D'] - Q['S'] * c['g'] / Q['T']

def B_fun(r, h, p, q):   # (r-a) q' = B
    return Nfun(r, h, p, q) * 768 / (13 * r * (r - 6))

def B_q(r, h, p, q):
    return N_q(r, h, p, q) * 768 / (13 * r * (r - 6))

def F_fun(r, h, p, q):   # (r-6) q' = F
    return Nfun(r, h, p, q) * 768 / (r * (13 * r - 18))

def F_q(r, h, p, q):
    return N_q(r, h, p, q) * 768 / (r * (13 * r - 18))

# ---------- Taylor series engine ----------
class Series:
    """Taylor coefficients a_j of h(r0+s).  mode='regular' : a0,a1,a2 given.
    mode='singular': K T vanishes at r0 (r0 in {0, 18/13, 6} or a common zero T=S=0);
    a0,a1,a2 given and must satisfy the order-0 compatibility; then a_{n+2} is the
    unknown at order n >= 1."""

    def __init__(self, r0, a0, a1, a2, N, mode='regular'):
        self.r0 = mp.mpf(r0)
        P = {k: _shift(v, self.r0) for k, v in POLY.items()}
        self.P = P
        a = [mp.mpf(0)] * (N + 4)
        a[0], a[1], a[2] = a0, a1, a2
        hs, ps, qs, zs = [], [], [], []
        T, S, L, U, W1, KT, V = [], [], [], [], [], [], []

        def pc(poly, ser, n):  # n-th coeff of poly*ser
            s = mp.mpf(0)
            for i in range(min(n, len(poly) - 1) + 1):
                s += poly[i] * ser[n - i]
            return s

        def conv(A, B, n, start=0):
            return mp.fsum(A[i] * B[n - i] for i in range(start, n + 1))

        self.mode = mode
        for n in range(N):
            if mode == 'regular' or n == 0:
                hs.append(a[n]); ps.append((n + 1) * a[n + 1]); qs.append((n + 1) * (n + 2) * a[n + 2])
                T.append(3 * hs[n] + pc(P['cT'], ps, n))
                S.append(2 * hs[n] + pc(P['cS'], ps, n) + pc(P['D'], qs, n))
                L.append(4 * hs[n] - 2 * pc(P['r'], ps, n))
                U.append(pc(P['f'], ps, n) - pc(P['g'], qs, n))
                W1.append(pc(P['l'], ps, n) + pc(P['m'], qs, n))
                KT.append(pc(P['k'], T, n))
                V.append(conv(L, T, n) - U[n])
                if mode == 'regular':
                    rest = (mp.fsum(KT[j] * zs[n - j] for j in range(1, n + 1)) if n >= 1 else 0) \
                        - conv(T, W1, n) + conv(V, S, n)
                    zn = -rest / KT[0]
                    zs.append(zn)
                    a[n + 3] = zn / ((n + 1) * (n + 2) * (n + 3))
                else:
                    self.E0 = -T[0] * W1[0] + V[0] * S[0]
                continue
            # singular mode, order n >= 1 : unknown a[n+2]
            hs.append(a[n]); ps.append((n + 1) * a[n + 1])
            Tn = 3 * hs[n] + pc(P['cT'], ps, n)
            T.append(Tn)
            Ln = 4 * hs[n] - 2 * pc(P['r'], ps, n)
            L.append(Ln)
            KT.append(pc(P['k'], T, n))
            LTn = conv(L, T, n)
            # residual at x = a_{n+2} = 0, then exact affine slope (no cancellation)
            qs_t = qs + [mp.mpf(0)]
            zs_t = zs + [mp.mpf(0)]
            Sn0 = 2 * hs[n] + pc(P['cS'], ps, n) + pc(P['D'], qs_t, n)
            Un0 = pc(P['f'], ps, n) - pc(P['g'], qs_t, n)
            W1n0 = pc(P['l'], ps, n) + pc(P['m'], qs_t, n)
            S_t = S + [Sn0]; W1_t = W1 + [W1n0]; V_t = V + [LTn - Un0]
            E0v = mp.fsum(KT[j] * zs_t[n - j] for j in range(1, n + 1)) \
                - conv(T, W1_t, n) + conv(V_t, S_t, n)
            c = (n + 1) * (n + 2)
            slope = c * (n * KT[1] - T[0] * P['m'][0] + V[0] * P['D'][0] + S[0] * P['g'][0])
            x = -E0v / slope
            a[n + 2] = x
            qn = c * x
            qs.append(qn)
            zs.append(n * c * x)
            S.append(Sn0 + P['D'][0] * qn)
            U.append(Un0 - P['g'][0] * qn)
            W1.append(W1n0 + P['m'][0] * qn)
            V.append(LTn - U[n])
            if n == 1:
                self.mult1 = slope
        self.a = a[:N + 2] if mode != 'regular' else a[:N + 3]
        self.N = N

    def state(self, s, nder=3):
        """(h, p, q, z, w) at r0+s."""
        a = self.a
        out = []
        for d in range(nder + 1):
            v = mp.mpf(0)
            for j in range(len(a) - 1, d - 1, -1):
                coef = a[j]
                for t in range(d):
                    coef *= (j - t)
                v = v * s + coef
            out.append(v)
        return out

    def step_estimate(self, eps):
        a = self.a
        n = len(a) - 1
        est = mp.inf
        for j in (n - 1, n):
            cj = abs(a[j]) * j * (j - 1)
            if cj != 0:
                est = min(est, (eps / cj) ** (mp.mpf(1) / (j - 2)))
        return est


def integrate(r0, y, r1, N=40, rel=None, record=None, monitor=None, maxsteps=200000, min_step=None):
    """Taylor integration of (h,p,q) from r0 to r1 (either direction), landing exactly on r1.
    record(r, Series) called at every accepted base point (and at r1).  monitor(r, state)->True stops."""
    r = mp.mpf(r0); r1 = mp.mpf(r1)
    h, p, q = y
    if rel is None:
        rel = mp.mpf(10) ** (-(mp.mp.dps - 6))
    direction = 1 if r1 > r else -1
    steps = 0
    while True:
        ser = Series(r, h, p, q / 2, N)
        if record is not None:
            record(r, ser)
        if r == r1:
            return (h, p, q), steps, ser
        scale = max(mp.mpf(1), abs(h), abs(p), abs(q))
        st = ser.step_estimate(rel * scale)
        rem = abs(r1 - r)
        if st >= rem:
            st = rem
            rn = r1
        else:
            rn = r + direction * st
        if min_step is not None and st < min_step:
            return (h, p, q), steps, ser
        s = rn - r
        h, p, q, _ = ser.state(s, 2) + [None]
        r = rn
        steps += 1
        if monitor is not None and monitor(r, (h, p, q)):
            ser = Series(r, h, p, q / 2, N)
            return (h, p, q), steps, ser
        if steps > maxsteps:
            raise RuntimeError("too many steps")


def compat_roots(r0, h, p):
    """roots q of the order-0 compatibility E0(q)=0 at a fixed singular point (K(r0)=0)."""
    vals = []
    for qq in (-1, 0, 1):
        Q = quantities(mp.mpf(r0), h, p, mp.mpf(qq))
        vals.append(-Q['T'] * Q['W1'] + (Q['L'] * Q['T'] - Q['U']) * Q['S'])
    e_m, e_0, e_p = vals
    A2 = (e_p + e_m) / 2 - e_0
    A1 = (e_p - e_m) / 2
    A0 = e_0
    if abs(A2) < mp.mpf(10) ** (-(mp.mp.dps - 10)) * (abs(A1) + abs(A0)):
        return [-A0 / A1]
    disc = A1 ** 2 - 4 * A2 * A0
    sq = mp.sqrt(disc)
    return [(-A1 - sq) / (2 * A2), (-A1 + sq) / (2 * A2)]


def origin_germ(h0, p0, N=60):
    (q0,) = compat_roots(0, h0, p0)
    return Series(0, h0, p0, q0 / 2, N, mode='singular')


def a_germ(ha, pa, qguess, N=60):
    roots = compat_roots(A_SING_mp(), ha, pa)
    q0 = min(roots, key=lambda x: abs(x - qguess))
    return Series(A_SING_mp(), ha, pa, q0 / 2, N, mode='singular')


def six_germ(h6, p6, N=60):
    (q0,) = compat_roots(6, h6, p6)
    return Series(6, h6, p6, q0 / 2, N, mode='singular')


def movable_germ(R, P, N=60):
    R = mp.mpf(R); P = mp.mpf(P)
    hc = -(6 + R) * P / 6
    qc = 2 * P * (17 * R - 6) / (27 * (R - 2) ** 2)
    return Series(R, hc, P, qc / 2, N, mode='singular')


def A_SING_mp():
    return mp.mpf(18) / 13


def beta_star(R):
    R = mp.mpf(R)
    return 10 * (R - 2) ** 2 * (R + 3) * (41 * R ** 4 + 507 * R ** 3 - 1827 * R ** 2 - 3672 * R + 6804) / \
        (R * (R - 6) * (13 * R - 18) * (223 * R ** 2 - 564 * R + 684))
