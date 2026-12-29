"""Numerical spin -2 harmonics and a multi-centre Leaver method, M=1.
All returned coefficients are estimates. The midpoint operations are intentional.
"""

from math import factorial

from flint import acb, acb_mat, acb_poly, arb, ctx

I = acb(0, 1)


def off(l, m):
    return (arb((l * l - m * m) * (l * l - 4)) / (l * l * (4 * l * l - 1))).sqrt()


def spectrum(m, c, size, count):
    # X from the Jacobi recurrence of the factored spin harmonics
    X = acb_mat(size + 1, size + 1)
    for k in range(size + 1):
        l = m + k
        X[k, k] = arb(2 * m) / (l * (l + 1))
        if k:
            X[k, k - 1] = X[k - 1, k] = off(l, m)
    A = -c * (4 * X + c * (X * X))
    M = acb_mat(size, size)
    for j in range(size):
        for k in range(max(0, j - 2), min(size, j + 3)):
            M[j, k] = A[j, k].mid()
        M[j, j] += (j + m) * (j + m + 1) - 2
    vals, right = M.eig(right=True, algorithm="approx")
    order = sorted(range(size), key=lambda j: float(vals[j].real))[:count]
    modes = []
    for k, j in enumerate(order):
        v = [right[l, j] / right[k, j] for l in range(size)]
        norm = sum(abs(x) ** 2 for x in v).sqrt()
        modes.append((vals[j].mid(), [(x / norm).mid() for x in v]))
    return modes


def harmonics(m, x, size):
    # Spherical basis, phi=0, Condon-Shortley for l=m even.
    c = (
        arb((2 * m + 1) * factorial(2 * m)) / (4 * arb.pi() * factorial(m - 2) * factorial(m + 2))
    ).sqrt() / 2**m
    v = c * (1 + x) ** ((m + 2) // 2) * (1 - x) ** ((m - 2) // 2)
    dv = v * (2 - m * x) / (1 - x * x)
    values = [v]
    derivatives = [dv]
    for k in range(1, size):
        l = m + k - 1
        g = x - arb(2 * m) / (l * (l + 1))
        values.append(((g * values[-1] - off(l, m) * values[k - 2]) / off(l + 1, m)).mid())
        derivatives.append(
            (
                (values[k - 1] + g * derivatives[-1] - off(l, m) * derivatives[k - 2])
                / off(l + 1, m)
            ).mid()
        )
    return values, derivatives


def rows(a, w, E, s, d):
    # Coefficients of Delta d^2 + (s+1) Delta' d + potential after
    # logarithmic differentiation of exp(iwr) L^(2iw-1) z^-P Delta^-s.
    # u=(z-1+d)/d and z=(r-r+)/L.  d=1 on the horizon panel.
    b = (1 - a * a).sqrt()
    m = 3 - s // 2
    W = I * w
    P = I * (2 * (1 + b) * w - m * a) / (2 * b)
    lam = E + (a * w) ** 2 - 2 * m * a * w
    z = 1 - d
    # express the first derivative in powers of (1-z)
    H = 3 + s - 2 * P - 4 * W
    J = -2 - 2 * s + 4 * (1 - b) * W
    Q = (1 + s - 2 * P) * (1 - 4 * W)
    p = [z, d - 2 * z, z - 2 * d, d]
    t = [4 * b * W / d + J + d * H, -J - 2 * d * H, d * H]
    v = [1 + 2 * P + 2 * (1 - 4 * P) * (1 + b) * W - lam + Q * z, d * Q]
    return [x.mid() for x in p + t + v]


def forward(row, N, pairs, forcing=None):
    """Advance the value and first derivative. First solution is homogeneous."""
    p, q, r, h, l, m, k, v, g = row
    horizon = p == 0
    seq = []
    for j, (y, yp) in enumerate(pairs):
        rhs = None if not j or forcing is None else forcing[j - 1]
        a = [y] if horizon else [y, yp]
        for n in range(N):
            b = (n + 1) * (n * q + l)
            c = n * ((n - 1) * r + m) + v
            e = (n - 1) * ((n - 2) * h + k) + g
            o = (rhs[n] if rhs is not None else acb(0)) - c * a[n]
            if n:
                o -= e * a[n - 1]
            if horizon:
                new = o / b
            else:
                new = (o - b * a[n + 1]) / ((n + 1) * (n + 2) * p)
            a.append(new.mid())
        seq.append(a)
    return seq


def half(y):
    f = acb_poly(y)
    return f(arb(1) / 2).mid(), (f.derivative()(arb(1) / 2) / 2).mid()


def outer(row, N, forcing=(), need=False):
    # Impose a zero terminal coefficient. Backward reduction keeps the two
    # ordinary-point starting coefficients until row zero. One is then free.
    p, q, r, h, l, m, k, v, g = row
    A = B = acb(0)
    T = [acb(0)] * len(forcing)
    steps = []
    for n in range(N, -1, -1):
        a = (n + 1) * (n + 2) * p
        b = (n + 1) * (n * q + l)
        c = n * ((n - 1) * r + m) + v
        e = (n - 1) * ((n - 2) * h + k) + g
        inv = (1 / (b + a * A)).mid()
        A, B = (-(c + a * B) * inv).mid(), (-e * inv).mid()
        T = [((f[n] - a * t) * inv).mid() for f, t in zip(forcing, T)]
        if need:
            steps.append((A, B, T))
    return A, T, steps


def expand(steps, starts):
    sol = [[acb(0), start] for start in starts]
    for a, b, extra in reversed(steps):
        for y, t in zip(sol, extra or [0]):
            y.append((y[-1] * a + y[-2] * b + t).mid())
    return [y[1:] for y in sol]


def panels(a):
    d = arb(1)
    while d > (1 - a * a).sqrt() / 2:
        yield d, False
        d /= 2
    # leave horizon and angular poles well outside the last disk
    yield d, True


def determinant(a, w, order, depth, size, retain=False):
    E, u = spectrum(2, a * w, size, 1)[0]
    y, v = acb(1), None
    sols = []
    for d, last in panels(a):
        row = rows(a, w, E, 2, d)
        if last:
            A, _, st = outer(row, depth, need=retain)
            if retain:
                out = expand(st, [y])[0]
                sols.append(out)
                return E, u, sols, (v - A * y).mid()
            return (v - A * y).mid()
        seq = forward(row, order, [(y, v)])[0]
        if retain:
            sols.append(seq)
        y, v = half(seq)


def parent(spin, order, depth, size, verbose=False):
    # secant in the near-horizon scale. Low precision warmup then the full grid.
    work = ctx.dps
    for stage in range(3):
        ctx.dps = [32, 65, work][stage]
        a = arb(spin)
        b = (1 - a * a).sqrt()
        if stage == 0:
            w = (
                acb(0.325, -0.09)
                if a < 0
                else acb(0.3737, -0.089)
                if a < 0.25
                else acb(0.53, -0.08)
                if a < 0.75
                else acb(0.59, -0.076)
                if a < 0.85
                else acb(0.745, -0.053)
                if a < 0.98
                else 1 - b * acb(1.025, 0.25)
            )
        o, n, s = [(100, 300, 14), (215, 1100, 24), (order, depth, size)][stage]

        def F(z):
            return determinant(a, z, o, n, s)

        f = F(w)
        step = b * arb(10) ** [-4, -16, -35][stage]
        z = (w + step).mid()
        for it in range(15):
            val = F(z)
            corr = (val * ((z - w) / (val - f))).mid()
            w, z, f = z, (z - corr).mid(), val
            if verbose:
                print(stage, it, z.str(15), abs(corr).str(4), flush=True)
            if abs(corr) < b * arb(10) ** [-19, -41, -min(85, work - 14)][stage]:
                break
        else:
            raise ArithmeticError("root did not settle")
        w = z
    E, u, sols, err = determinant(a, w, order, depth, size, True)
    return a, w, E, u, sols, err


if __name__ == "__main__":
    import sys
    import time

    for spin in sys.argv[1:]:
        t = time.time()
        ctx.dps = 100
        a, w, E, u, sols, err = parent(spin, 320, 2200, 40, True)
        print(
            spin, w.str(80), E.str(12), abs(err).str(4), abs(sols[-1][-1]).str(4), time.time() - t
        )
