"""Driven solve: repeated Taylor continuation plus a minimal-series outer boundary."""

import json
import sys
import time
from pathlib import Path

from flint import acb, acb_mat, acb_poly, acb_series, arb, ctx

from kernel import dataset, gauss, pack, unpack
from waves import (
    I,
    expand,
    forward,
    half,
    harmonics,
    outer,
    panels,
    parent,
    rows,
    spectrum,
)


def invpoly(f, N):
    g = acb_series(f.coeffs(), prec=N).inv()
    return acb_poly([x.mid() for x in g.coeffs()])


def transform(a, w, d, multipoles, nodes, raw, N):
    # project rational kernels, before convolving with Y and its derivative
    b = (1 - a * a).sqrt()
    t = acb_poly([d, -d]) * (1 / (2 * b))
    h = 1 + (1 - b) * t
    mon = [(t ** (22 - j)) * (h**j) for j in range(23)]
    change = acb_mat([[f[k].mid() for k in range(23)] for f in mon])
    nums = (raw * change).mid().tolist()
    samples = []
    for j, (x, wt) in enumerate(nodes):
        den = (h - I * a * x * t) ** 7 * (h + I * a * x * t) ** 3
        rec = invpoly(den, N)
        ss = []
        for c in range(6):
            poly = (acb_poly(nums[6 * j + c]) * rec).truncate(N)
            ss.extend([poly[k].mid() for k in range(N)])
        samples.append(ss)
    return (multipoles * acb_mat(samples)).mid().tolist()


def forcing(a, w, d, y, kernels, N, last):
    b = (1 - a * a).sqrt()
    P = I * ((1 + b) * w - a) / b
    z = acb_poly([1 - d, d])
    t = acb_poly([d, -d]) * (1 / (2 * b))
    power = I * w * z + (2 * I * w - 1) * t * z - P * 2 * b * t * t - 4 * (1 - b * t) * t
    # F = z Y, D = z R'/prefactor. R = prefactor * Y.
    y = acb_poly(y)
    F = z * y
    D = power * y + (2 * b / d) * t * t * z * y.derivative()
    data = [t * F * F, t * F * D, t * D * D]
    inv = None if d == 1 else invpoly(z**8, len(y) + 1 if not last or d == arb("0.5") else N)
    out = []
    err = arb(0)
    for ks in kernels:
        pair = []
        for start in [0, 3]:
            if not (last and d < arb("0.5")):
                p = sum(
                    data[j] * acb_poly(ks[(start + j) * N : (start + j + 1) * N]) for j in range(3)
                )
            if inv is None:
                err = max(err, max(abs(p[j].mid()) for j in range(8)))
                p = p.right_shift(8)
            elif last and d < arb("0.5"):
                p = sum(
                    data[j]
                    * (acb_poly(ks[(start + j) * N : (start + j + 1) * N]) * inv).truncate(N)
                    for j in range(3)
                )
            else:
                p = p * inv
            pair.append([p[k].mid() for k in range(len(y))])
        out.append(pair)
    return out, err


def solve(path, custom=None, progress=False, controls=False):
    data = json.loads(path.read_text())
    level = data["level"]
    spin = data["spin"]
    ctx.dps, order, depth, q, size, count, n = dataset(spin, level)
    if custom:
        ctx.dps, order, depth, size, count = custom
    ctx.cap = max(depth + 10, order + 15)
    a, w, E, v, yy, res = parent(spin, order, depth, size)
    drift = abs(w - unpack(data["w"]))
    if drift > arb("1e-58"):
        raise ArithmeticError("parent mismatch " + str(drift))
    modes = spectrum(4, 2 * a * w, size, count if a != 0 else 1)
    # transpose dual, unit Hermitian norm for the right eigenfunction
    nodes = gauss(q)
    base = acb_mat([[2 * arb.pi() * wt * s for s in harmonics(4, x, size)[0]] for x, wt in nodes])
    dual = acb_mat([[z / sum(r * r for r in vj) for z in vj] for ej, vj in modes])
    proj = (dual * base.transpose()).mid()
    raw = acb_mat([[unpack(z) for z in p] for group in data["polys"] for p in group])
    if controls:
        # Force two counterfactual right sides through the same independent solve.
        # Negate RR and replace (R+M)^2 by (R-M)^2, using M^2=0 in this projection.
        mod = raw.tolist()
        for k in range(0, len(mod), 6):
            for j in range(k, k + 3):
                mod[j + 3] = [2 * x - y for x, y in zip(mod[j], mod[j + 3])]
                mod[j] = [-x for x in mod[j]]
        raw = acb_mat(mod)
    # At panel boundaries carry an affine constraint on the next derivative.
    # This avoids subtracting two horizon shots amplified by b^(-ell).
    jumps = [(None, None, None)] * len(modes)
    coeff = []
    start = time.time()
    for idx, (d, last) in enumerate(panels(a)):
        N = order + 12
        if last:
            N = order + 95
        ker = transform(a, w, d, proj, nodes, raw, N)
        rhs, err = forcing(a, w, d, yy[idx], ker, N, last)
        if not idx:
            pole = err
        for j, (ej, vj) in enumerate(modes):
            row = rows(a, 2 * w, ej, -2, d)
            slope, r1, r2 = jumps[j]
            if last:
                A, T, steps = outer(row, depth, rhs[j], True)
                starts = [((t - r) / (slope - A)).mid() for t, r in zip(T, [r1, r2])]
                sols = expand(steps, starts)
                fac = 1 / (2 * w**6 * sum(yy[-1]) ** 2)
                coeff.append([(sum(sol) * fac).mid() for sol in sols])
            else:
                sol = forward(row, order, [(acb(1), slope), (acb(0), r1), (acb(0), r2)], rhs[j])
                (h, hp), (l, lp), (m, mp) = map(half, sol)
                slope = (hp / h).mid()
                jumps[j] = slope, (lp - l * slope).mid(), (mp - m * slope).mid()
        if progress:
            print("panel", idx, len(yy), round(time.time() - start, 1), flush=True)
    rep = dict(
        spin=spin,
        level=level,
        dps=ctx.dps,
        q=q,
        size=size,
        count=len(modes),
        order=order,
        depth=depth,
        panels=len(yy),
        w=pack(w),
        eigen_res=pack(abs(res))[0],
        parent_delta=pack(drift)[0],
        null_error=data["nullerr"],
        degree_check=data["err"],
        pole_max=pack(pole)[0],
    )
    for j, name in enumerate(["dir", "total"]):
        terms = [(r[j] * mode[1][0] / v[0] ** 2).mid() for r, mode in zip(coeff, modes)]
        rep["Y_" + name] = pack(sum(terms))
        rep["S_" + name] = pack(coeff[0][j])
        rep["end_" + name] = pack(abs(terms[-1]) if len(terms) > 1 else arb(0))[0]
        if len(terms) > 1:
            rep["S5_" + name] = pack(coeff[1][j])
            rep["S6_" + name] = pack(coeff[2][j])
    if controls:
        rep["control"] = "negative direct, eta=-1 total"
    return rep


if __name__ == "__main__":
    for job in sys.argv[1:]:
        start = time.time()
        result = solve(Path(".work/" + job + ".json"), progress=True)
        print(
            job,
            round(time.time() - start, 1),
            result["pole_max"],
            result["Y_dir"],
            result["Y_total"],
            flush=True,
        )
        Path(".work/" + job + ".out").write_text(json.dumps(result, indent=2))
