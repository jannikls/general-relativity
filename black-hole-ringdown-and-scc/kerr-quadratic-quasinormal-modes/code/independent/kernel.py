"""Recover degree-22 radial polynomials from the independent local tensor code."""

import json
import sys
import time
from pathlib import Path

from flint import acb, acb_poly, arb, ctx

from curvature import compiler
from waves import I, harmonics, parent


def pack(z):
    return [t.mid().str(ctx.dps + 3, radius=False) for t in (z.real, z.imag)]


def unpack(z):
    return acb(*z)


def dataset(spin, level):
    # working precision, finite Taylor depth, final Leaver depth, Gauss order,
    # angular matrix dimension, daughter count, radial samples
    a = float(spin)
    return [
        (85, 245, 2000, 12 if a == 0 else 76, 40, 26, 24),
        (
            105 if a < 0.99999 else 118 if a < 0.99999999 else 160,
            312,
            3150,
            16 if a == 0 else 96,
            48,
            32,
            25,
        ),
        (
            119 if a < 0.99999 else 142 if a < 0.99999999 else 186,
            380,
            4600,
            20 if a == 0 else 106,
            58,
            37,
            26,
        ),
        (140, 420, 6650, 24, 60, 1, 29),
    ][level]


def gauss(n):
    return [arb.legendre_p_root(n, j, weight=True) for j in range(n)]


def generate(spin, level, path):
    start = time.time()
    ctx.dps, order, depth, q, size, count, n = dataset(spin, level)
    a, w, E, v, yy, res = parent(spin, order, depth, size)
    # shift away from real-axis poles of intermediate expressions
    rs = [(acb(2 * j + arb("0.473")) / n).exp_pi_i() * arb("1.65") for j in range(n)]
    f, _ = compiler()
    diag, _ = compiler(True)
    out = []
    err = arb(0)
    nullerr = arb(0)
    for k, (x, wt) in enumerate(gauss(q)):
        u = (1 - x * x).sqrt()
        args = []
        for sign in [1, -1]:
            H, Hx = harmonics(2, sign * x, size)
            args.extend(
                [
                    sum(j * l for j, l in zip(v, H)).mid(),
                    (-sign * u * sum(j * l for j, l in zip(v, Hx))).mid(),
                ]
            )
        if k in (0, q // 2, q - 1):
            nulls = diag(I, a, w, E, acb(3), x, u, acb(1), acb(2), *args)
            nullerr = max(nullerr, max(abs(z.mid()) for z in nulls))
        y = []
        for r in rs:
            denom = (r - I * a * x) ** 7 * (r + I * a * x) ** 3
            vals = [
                f(I, a, w, E, r, x, u, acb(l), acb(t), *args) for l, t in [(1, 0), (0, 1), (1, 1)]
            ]
            y.append([denom * z for g, h, j in zip(*vals) for z in (g, j - g - h, h)])
        polys = []
        for samples in zip(*y):
            p = acb_poly.interpolate(rs, samples)
            err = max(err, max(abs(p[j].mid()) for j in range(23, n)))
            polys.append([pack(p[j]) for j in range(23)])
        out.append(polys)
    info = dict(
        spin=spin, level=level, w=pack(w), polys=out, err=pack(err)[0], nullerr=pack(nullerr)[0]
    )
    path.write_text(json.dumps(info))
    print(
        path,
        "tensor/degree residuals",
        nullerr.str(5),
        err.str(5),
        round(time.time() - start, 1),
        flush=True,
    )


if __name__ == "__main__":
    Path(".work").mkdir(exist_ok=True)
    for job in sys.argv[1:]:
        spin, l = job.split(":")
        generate(spin, int(l), Path(".work/" + job + ".json"))
