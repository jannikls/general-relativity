#!/usr/bin/env python3
"""Independent coordinate test of the curvature equation (Python 3 + mpmath).

Run with python3 -B outside_lineage_check.py. No project imports, stored
curvature, vierbein, connection coefficients in a principal frame, finite
differences or symbolic GR package. Taylor series in the two non-Killing
coordinates give metric derivatives through order four, hence both waves
directly. The odd eigenvalues determine f up to a constant local sign. The
trace test separately uses the *full* six-dimensional two-form operator.

The target residual is 1e-60, with extra working precision for cancellation
(e.g. tr(W^2)/2 - 3w^2 close to a double degeneration). Asymptotic tests at
finite distances have their own tolerances. These samples are diagnostics,
not interval bounds or a uniqueness argument.
"""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import mpmath
from mpmath import mp

mp.dps = 160
R = mp.mpf
I = mp.j
GOAL = R("1e-60")
ORDER = 4
IND = range(4)
PAIRS = ((0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2))
SIX = range(6)
TWO = range(2)
ORBIT = (0, 3)
worst = {}


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def check(label, error, bound=GOAL):
    error = abs(error)
    require(mp.isfinite(error) and error < bound,
            f"{label} error {mp.nstr(error, 10)} >= {mp.nstr(bound, 10)}")
    if bound == GOAL:
        worst[label] = max(error, worst.get(label, 0))
    return error


def series(value):
    return value if isinstance(value, Jet) else Jet({(0, 0): value} if value else {})


class Jet:
    """Truncated coefficient array for x^j y^k with j + k <= 4."""
    __slots__ = ("terms",)

    def __init__(self, terms):
        self.terms = terms

    def __add__(self, other):
        result = self.terms.copy()
        for key, value in series(other).terms.items():
            result[key] = result.get(key, 0) + value
        return Jet(result)

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        result = {}
        for (a, b), x in self.terms.items():
            for (c, d), y in series(other).terms.items():
                if a+b+c+d <= ORDER:
                    key = (a+c, b+d)
                    result[key] = result.get(key, 0) + x*y
        return Jet(result)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if isinstance(exponent, int) and exponent >= 0:
            power = series(1)
            for _ in range(exponent):
                power *= self
            return power
        # Compose the ordinary binomial series about the central value.
        center = value(self)
        u = (self-center) * (R(1) / center)
        total = term = series(mp.power(center, exponent))
        for j in range(1, ORDER+1):
            term *= u * ((exponent-(j-1)) / R(j))
            total += term
        return total

    def __truediv__(self, other):
        return self * (series(other)**-1)

    def __rtruediv__(self, other):
        return (self**-1) * other


def value(a):
    return series(a).terms.get((0, 0), 0)


def derivative(a, i):
    if i == 1:
        return Jet({(j-1, k): j*v for (j, k), v in series(a).terms.items() if j})
    if i == 2:
        return Jet({(j, k-1): k*v for (j, k), v in series(a).terms.items() if k})
    return series(0)


def exp(a):
    u = a-value(a)
    total = term = series(mp.exp(value(a)))
    for j in range(1, ORDER+1):
        term *= u * (1/R(j))
        total += term
    return total


def log(a):
    u = (a-value(a)) / value(a)
    return sum(((-1)**(j+1) / R(j))*u**j for j in range(1, ORDER+1)) + mp.log(value(a))


def sincos(a):
    plus, minus = exp(I*a), exp(-I*a)
    return (plus-minus)/(2*I), (plus+minus)/2


def block(tt, xx, yy, pp, tp=0):
    return [[tt, 0, 0, tp], [0, xx, 0, 0], [0, 0, yy, 0], [tp, 0, 0, pp]]


def carter(r, p, a, h, mass, nut, acc):
    """Carter coordinates (tau,r,p,psi), including the uncharged PD family."""
    k, e = a*a, 1-h*a*a
    q = k-2*mass*r+e*r*r-2*acc*nut*r**3-(h+acc*acc*k)*r**4
    u = k+2*nut*p-e*p*p+2*acc*mass*p**3-(h+acc*acc*k)*p**4
    s, c = r*r+p*p, (1-acc*r*p)**-2
    return block(c*(u-q)/s, c*s/q, c*s/u, c*(u*r**4-q*p**4)/s,
                 -c*(q*p*p+u*r*r)/s)


def curzon(rho, y):
    radius2 = rho*rho + y*y
    potential = -(radius2**R("-.5"))
    k = -rho*rho/(2*radius2**2)
    base = exp(2*(k-potential))
    return block(-exp(2*potential), base, base, rho*rho*exp(-2*potential))


def kasner(x, y, h):
    """Radial Kasner with exponents (1+i, -1, 1-i) and a real Lorentz block.

    B = tr(g_slice^-1 g_slice'/2) = k cot(kx), k=3 sqrt(h).
    Each logarithmic scale is log(sin(kx))/3 + (p-1/3) log(tan(kx/2)).
    The exponents have sum and sum of squares 1. The orbit block represents
    the conjugate pair. Its axes turn with x, giving genuine twist.
    """
    s, c = sincos(3*mp.sqrt(h)*x)
    u = log(s/(1+c))
    volume = s**(R(2)/3)
    angular = volume*exp(4*u/3)
    sn, cs = sincos(2*u)
    return block(-angular*cs, 1, volume*exp(-8*u/3), angular*cs, angular*sn)


def distorted(x, y, a2):
    """Weyl quadrupole U = a2 (z^2 - rho^2/2) in prolate coordinates."""
    rho2 = (x*x-1)*(1-y*y)
    z = x*y
    u = a2*(z*z-rho2/2)
    k = -2*a2*x*(1-y*y) + a2*a2*rho2*(rho2/4-2*z*z)
    b = (x+1)**2 * exp(-2*u)
    q = b*exp(2*k)
    return block(-(x-1)*exp(2*u)/(x+1), q/(x*x-1), q/(1-y*y), b*(1-y*y))


def matrix(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def central(m):
    return [[value(a) for a in row] for row in m]


def apply(m, v):
    return [sum(a*b for a, b in zip(row, v, strict=True)) for row in m]


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in zip(*b)]
            for row in a]


def det2(m):
    return m[0][0]*m[1][1] - m[0][1]*m[1][0]


def inverse2(m):
    d = det2(m)
    return [[m[1][1]/d, -m[0][1]/d], [-m[1][0]/d, m[0][0]/d]]


def skew(v):
    u = matrix(4, lambda i, j: 0)
    for (i, j), a in zip(PAIRS, v, strict=True):
        u[i][j], u[j][i] = a, -a
    return u


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def coordinates(x, y):
    return Jet({(0, 0): x, (1, 0): R(1)}), Jet({(0, 0): y, (0, 1): R(1)})


class Geometry:
    def __init__(self, g, h):
        self.g, self.h = g, h
        det = g[0][0]*g[3][3]-g[0][3]**2
        volume = (-det*g[1][1]*g[2][2])**R(".5")
        gi = block(g[3][3]/det, series(1)/g[1][1], series(1)/g[2][2],
                   g[0][0]/det, -g[0][3]/det)
        self.inv = central(gi)
        dg = [matrix(4, lambda i, j: derivative(g[i][j], a)) for a in IND]
        gamma = [matrix(4, lambda i, j: sum(
            gi[a][k]*(dg[i][k][j]+dg[j][k][i]-dg[k][i][j])
            for k in IND)*R(".5")) for a in IND]
        self.G = [central(row) for row in gamma]

        # R^a_{bcd} from ordinary coordinate derivatives of Christoffels.
        def riemann(a, b, c, d):
            return (derivative(gamma[a][b][d], c) - derivative(gamma[a][b][c], d)
                    + sum(gamma[a][c][e]*gamma[e][d][b]
                          - gamma[a][d][e]*gamma[e][c][b] for e in IND))

        full = {(a, b, c, d): riemann(a, b, c, d)
                for a in IND for b in IND for c, d in PAIRS}
        full.update({(a, b, d, c): -r for (a, b, c, d), r in full.items()})
        for i in IND:
            for j in IND:
                ric = sum(value(full.get((k, i, k, j), 0)) for k in IND)
                check("Ric=3hg", (ric-3*h*value(g[i][j]))/(1+abs(value(g[i][j]))))

        lower = [[sum(g[a][e]*full[e, b, c, d] for e in IND)
                  for c, d in PAIRS] for a, b in PAIRS]
        raise_pair = [[gi[a][c]*gi[b][d]-gi[a][d]*gi[b][c]
                       for c, d in PAIRS] for a, b in PAIRS]
        self.raise_pair = central(raise_pair)
        # On an Einstein four-metric the real Weyl action is R - h Id.
        # The six pairs already count the antisymmetry factor. For orientation
        # eps_0123 > 0, the star interchanges complementary raised pairs.
        W = product(lower, raise_pair)
        for i in SIX:
            W[i][i] -= h
        self.W = central(W)
        star = matrix(6, lambda i, j: volume * raise_pair[(i+3) % 6][j])
        self.star = central(star)
        proj = matrix(6, lambda i, j: ((1 if i == j else 0)+I*star[i][j])*R(".5"))
        self.P = central(proj)
        # Columns 01, 02 of the chiral projector span the orbit-odd plane.
        # Use the first two coordinate components as pivot rows.
        basis = [row[:2] for row in proj]
        self.lift = product(basis, inverse2(basis[:2]))
        red = product(W[:2], self.lift)
        trace = red[0][0]+red[1][1]
        delta = (trace**2-4*det2(red))**R(".5")
        self.roots = sorted(((trace+delta)/2, (trace-delta)/2),
                            key=lambda u: -abs(value(u)))
        self.red = red
        self.even = product(W[2:3], [[row[2]] for row in proj])[0][0]/proj[2][2]
        check("chiral trace", value(trace+self.even))
        w2p = product(product(self.W, self.W), self.P)
        self.half_trace = sum(w2p[i][i] for i in SIX)/2

    def nabla(self, v):
        u = skew(v)
        return [[value(derivative(u[i][j], a)) - sum(
                 self.G[k][a][i]*value(u[k][j])+self.G[k][a][j]*value(u[i][k])
                 for k in IND) for i, j in PAIRS] for a in IND]

    def grad(self, field):
        return [value(derivative(field, a)) for a in IND]

    def wave(self, field):
        grad = self.grad(field)
        return sum(self.inv[i][j]*(value(derivative(derivative(field, i), j))
                   - sum(self.G[k][i][j]*grad[k] for k in IND))
                   for i in IND for j in IND)

    def evaluate(self, branch=0, type_d=False):
        root, other = self.roots[branch], self.roots[1-branch]
        w, f = -root/2, (other-self.even)/2
        z = (-1/w)**(R(1)/3)  # M0 = 1. Local branches suffice here.
        r = self.red
        candidates = ([r[0][1], root-r[0][0]], [root-r[1][1], r[1][0]])
        vec = max(candidates, key=lambda a: sum(abs(value(b)) for b in a))
        raw = apply(self.lift, vec)
        raw2 = 2*dot(list(map(value, raw)), apply(self.raise_pair, list(map(value, raw))))
        # Only U and its first derivatives enter. Normalize with the full
        # metric jet, including the derivative of the raised-pair map.
        det = self.g[0][0]*self.g[3][3]-self.g[0][3]**2
        volume = (-det*self.g[1][1]*self.g[2][2])**R(".5")
        # For a -i eigenform, U^ab = -i U_complement / sqrt(-det g).
        norm = -2*I*sum(raw[i]*raw[(i+3) % 6] for i in SIX)/volume
        check("pair raising", value(norm)-raw2)
        scale = (-4/norm)**R(".5")
        if mp.re(value(raw[0]*scale)) < 0:
            scale = -scale
        U = [scale*a for a in raw]
        u = [value(a) for a in U]
        up = apply(self.raise_pair, u)
        check("U.U", 2*dot(u, up)+4)
        check("chirality", max(map(abs, (a+I*b for a, b in zip(apply(self.star, u), u)))))
        check("W eigenline", max(abs(a-value(root)*b) for a, b in zip(apply(self.W, u), u)))
        f2 = self.half_trace-3*value(w)**2
        check("trace f^2", (value(f)**2-f2)/(1 if type_d else abs(value(f)**2)))
        if type_d:
            check("type D", value(f))

        inv = self.inv
        du = self.nabla(U)
        up_du = [apply(self.raise_pair, row) for row in du]
        Wdu = [apply(self.W, row) for row in du]

        def contracted(first):
            return 2*sum(inv[i][j]*dot(first[i], up_du[j]) for i in IND for j in IND)

        S1, S2 = contracted(du), contracted(Wdu)
        # A(L) = U^ab nabla_a L_b/2, L a coordinate Killing field.
        A = [sum(upper*value(derivative(self.g[b][l], a)-derivative(self.g[a][l], b))
                 for upper, (a, b) in zip(up, PAIRS))*R(".5") for l in ORBIT]
        Uab = skew(u)
        dz = self.grad(z)
        gz = apply(inv, dz)
        udz = [sum(gz[i]*Uab[i][a] for i in IND) for a in IND]
        xi = apply(inv, udz)
        Aup = [sum(inv[i][j]*a for j, a in zip(ORBIT, A)) for i in ORBIT]
        a2 = dot(Aup, A)
        mixed = sum(a*udz[l] for a, l in zip(Aup, ORBIT))
        wc, zc, fc = value(w), value(z), value(f)
        dw = self.grad(w)
        boxz, boxw = self.wave(z), self.wave(w)
        check("UU row", 2*boxw+wc*S1+S2/2-12*self.h*wc-12*wc**2+4*fc**2)
        check("chain rule", boxz/zc+boxw/(3*wc)-4*dot(dw, apply(inv, dw))/(9*wc**2))
        smooth = 12*wc-6*self.h-2*boxz/zc-2*dot(dz, gz)/zc**2-S1/6-S2/(12*wc)
        potential = 4*a2-8*mixed/zc+smooth
        residual = None
        if not type_d:
            v = z**2*f
            wave = self.wave(v)
            source = potential*value(v)
            denom = abs(wave)+abs(source)
            require(denom > R("1e-45"), "v test is vacuous")
            residual = check("scalar PDE", (wave+source)/denom)
            require(abs(wave-source)/denom > R(".99"), "reversed-sign control passed")
        return {"A": A, "f": fc, "w": wc, "z": zc, "xi": xi, "V": potential,
                "res": residual, "Y": [z*a for a in U]}

    def current(self, result, target):
        # Independent trace of the covariant derivative of Y=zU.
        dy = [skew(row) for row in self.nabla(result["Y"])]
        div = [sum(self.inv[a][b]*dy[a][b][c] for a in IND for b in IND)/3
               for c in IND]
        for x, y, t in zip(result["xi"], apply(self.inv, div), target, strict=True):
            check("xi from dz", x-t)
            check("xi from div", y-t)


def fmt(x):
    return mp.nstr(x, 8)


def kerr_tests():
    a, h = R(".6"), R(".005")
    Q = lambda r: (r*r+a*a)*(1-h*r*r)-2*r
    P = lambda p: (a*a-p*p)*(1+h*p*p)
    dQ = lambda r: 2*r*(1-h*(2*r*r+a*a))-2
    dP = lambda p: -2*p*(1+h*(2*p*p-a*a))
    for r, p in ((R("2.9"), R(".27")), (mp.findroot(dQ, 9), R(0))):
        g = Geometry(carter(*coordinates(r, p), a, h, R(1), R(0), R(0)), h)
        principal = g.evaluate(0, True)
        target = -(dQ(r)**2/Q(r)+dP(p)**2/P(p))/(r*r+p*p)-18*h
        check("Kerr z", principal["z"]-(r-I*p))
        check("Kerr V", principal["V"]-target)
        if p == 0:
            check("critical margin", principal["V"]+18*h)
        g.current(principal, [1, 0, 0, 0])
        alternate = g.evaluate(1)
        check("alternate f", alternate["f"]**2-9*principal["w"]**2/4)
        print(f"Kerr-dS r={fmt(r)} p={fmt(p)} Re V={fmt(mp.re(principal['V']))}"
              f" |delta V|={fmt(abs(principal['V']-target))}"
              f" alternate PDE={fmt(alternate['res'])}")


def type_i_tests():
    for x, y in (("1.7", "2.3"), ("2.1", "-.65")):
        g = Geometry(curzon(*coordinates(R(x), R(y))), R(0))
        pair = [g.evaluate(j) for j in TWO]
        print(f"Curzon-Chazy rho={x} y={y} both odd lines PDE",
              *(fmt(a["res"]) for a in pair))
    for h, x in ((".01", "4.2"), (".004", "7.6")):
        coeff = kasner(*coordinates(R(x), R(0)), R(h))
        u, v = coeff[0][0], coeff[0][3]
        twist = value(u*derivative(v, 1)-v*derivative(u, 1))
        require(mp.re(value(u)) < 0 and abs(twist) > R(".01"), "twist control")
        g = Geometry(coeff, R(h))
        pair = [g.evaluate(j) for j in TWO]
        for result in pair:
            require(min(abs(mp.im(result[name])) for name in ("w", "f")) > R("1e-4"),
                    "complex Kasner test degenerate")
        print(f"twisting Lambda-Kasner h={h} x={x} |T wedge dT| coefficient"
              f"={fmt(abs(twist))} both odd lines PDE", *(fmt(a["res"]) for a in pair))


def boundary_tests():
    a2 = R(".1")
    boost = 4*mp.exp(-2*a2)  # 1/kappa for this choice of U
    corner_coeff = []

    def sample(label, dx, dy):
        # dx=x-1, dy=1-y. The normal lengths used in the potential
        # comparison are orbit lengths |K| and |Z| at the test point.
        m = distorted(*coordinates(1+dx, 1-dy), a2)
        s2 = -boost**2*value(m[0][0])
        d2 = value(m[3][3])
        ans = Geometry(m, R(0)).evaluate()
        ratio = ans["V"]/(-4/s2-4/d2)
        ak, az = boost*ans["A"][0], ans["A"][1]
        scale = (s2 if label == "horizon" else d2 if label == "axis" else s2*d2)
        quotient = abs(ans["f"])/scale
        print(f"distorted {label} dx={fmt(dx)} dy={fmt(dy)}"
              f" |K|/|Z|={fmt(mp.sqrt(s2/d2))} V/lead={fmt(mp.re(ratio))}"
              f" A(K)={fmt(mp.re(ak))} A(Z)/i={fmt(mp.im(az))}"
              f" scaled |f|={fmt(quotient)} PDE={fmt(ans['res'])}")
        error = abs(ratio-1)
        if label != "axis":
            error = max(error, abs(ak+1))
        if label != "horizon":
            error = max(error, abs(az-I))
        require(mp.re(ans["V"]) < 0 and quotient > R("1e-10"), "boundary control")
        return error, quotient

    for side in ("horizon", "axis"):
        vals = [sample(side, d, R(".7")) if side == "horizon" else
                sample(side, R(".2"), d) for d in map(R, ("1e-2", "1e-4", "1e-6", "1e-8"))]
        require(all(vals[j+1][0] < vals[j][0]/10 for j in range(len(vals)-1)),
                f"{side} convergence")
        check(f"{side} limit", vals[-1][0], R("1e-5"))
        check(f"{side} f order", vals[-1][1]/vals[-2][1]-1, R("1e-3"))

    # s=2 sqrt(2) exp(-a2) sqrt(dx), d=2 sqrt(2) exp(-a2) sqrt(dy)
    # are regular radial variables with unit leading coefficients at the
    # north corner. The requested ratios of s/d are exact by construction.
    for exponent in (-5, -3, 0, 3, 5):
        rate = mp.power(10, exponent)
        dx, dy = R("1e-8")*min(1, rate**2), R("1e-8")*min(1, rate**-2)
        check("corner rate", mp.sqrt(dx/dy)/rate-1)
        error, coeff = sample(f"corner s/d=1e{exponent}", dx, dy)
        check("corner limit", error, R("1e-5"))
        corner_coeff.append(coeff)
    check("corner f order", max(corner_coeff)/min(corner_coeff)-1, R("1e-5"))


def pd_tests():
    # With +2np in P, -2bnr^3 in Q and z_Kerr=r-ip, the mass factor is
    # M-i n. Equivalently set n_PD=-n to use c^3=M0/(M+i n_PD).
    # At p=b=0 the coordinate component R_(tau r p psi)=2n/r gives
    # Im(w)=n/r^3. The contrary sign is a tested negative control.
    a, h, mass = R(".6"), R(".005"), R("1.14")
    for r, p, n, b in (("2.9", "0", ".03", "0"), ("3.2", ".2", "0", ".02"),
                       ("2.9", ".27", ".03", ".02"), ("3.4", "-.18", "-.02", "-.01"),
                       ("2.9", ".27", "0", "0")):
        r, p, n, b = map(R, (r, p, n, b))
        g = Geometry(carter(*coordinates(r, p), a, h, mass, n, b), h)
        ans = g.evaluate(0, True)
        c = (1/(mass-I*n))**(R(1)/3)
        check("PD z", ans["z"]-c*(r-I*p)/(1-b*r*p))
        g.current(ans, [c, 0, 0, -I*b*c])
        if n:
            wrong = (1/(mass+I*n))**(R(1)/3)
            require(abs(ans["xi"][0]-wrong) > R(".001"), "NUT sign control passed")
        imaginary = max(abs(mp.im(t)) for t in ans["xi"])
        require((imaginary < GOAL) == (b == 0 and n == 0), "reality test")
        print(f"PD n={fmt(n)} b={fmt(b)} xi_tau={fmt(ans['xi'][0])}"
              f" xi_psi={fmt(ans['xi'][3])} max |Im xi|={fmt(imaginary)}")


def main():
    print(f"mpmath {mpmath.__version__}, {mp.dps} working digits, residual threshold {fmt(GOAL)}")
    kerr_tests()
    type_i_tests()
    boundary_tests()
    pd_tests()
    print("Maximum errors over samples")
    for label, error in sorted(worst.items()):
        print(f"  {label}  {fmt(error)}")
    print("PASS  frame-free coordinate checks, sign controls and sampled boundary limits")


if __name__ == "__main__":
    main()
