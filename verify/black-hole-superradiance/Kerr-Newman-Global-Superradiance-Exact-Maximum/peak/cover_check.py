if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Exact outer projection of the closed dyadic leaves."""

import gzip, csv, math
from pathlib import Path
from collections import Counter
from functools import lru_cache

__author__ = "Jannik Schilling"
ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent / "radial"
U = 1 << 64
T = 1 << 20


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def ceil(a, b):
    return -((-a) // b)


@lru_cache(None)
def project(x, X, l, L, s, S, d, D):
    # All lengths in units of U^-1. Round both b and the physical spin loss out.
    b = l * s * (U - 2 * X) // (2 * X * U)
    B = ceil(L * S * (U - 2 * x), 2 * x * U)
    lo = max(0, (U - 2 * X) * (U - S) * U - X * B**2)
    hi = max(0, (U - 2 * x) * (U - s) * U - x * b**2)

    def y(z, f, upper):
        a = (U - 2 * z) * U
        num = math.isqrt(a * a + 4 * z * f) - a
        return ceil(num + 1, 2 * z) if upper else num // (2 * z)

    u, v = y(x, lo, False), y(X, hi, True)
    need(0 <= u <= v < U, "spin")
    c = max(0, (u * (2 * U - u) - B**2) // U)
    C = max(c, ceil(v * (2 * U - v) - b**2, U))
    # Add a whole tick so the native interval projection can check independently.
    A = U // T
    return (
        x // A,
        ceil(X, A),
        b // A - 1,
        ceil(B, A) + 1,
        max(0, c // A - 1),
        ceil(C, A) + 1,
        d // A - 1,
        ceil(D, A) + 1,
    )


def fragments(i, r):
    x, X, b, B, c, C, d, D = r
    need(0 < b < B and 0 <= c < C and d < D, "projection")
    for j in range(b * 32 // T, ceil(B * 32, T)):
        for k in range(c * 16 // T, ceil(C * 16, T)):
            yield (
                (i, j, k, int(d < T // 20)),
                (
                    x,
                    X,
                    max(b, j * T // 32),
                    min(B, (j + 1) * T // 32),
                    max(c, k * T // 16),
                    min(C, (k + 1) * T // 16),
                    d,
                    D,
                ),
            )


def load():
    with (BASE / "open.csv").open() as f:
        bins = list(csv.DictReader(f))
    need([int(r["i"]) for r in bins] == list(range(104, 116)), "bins")
    stat = Counter()
    caps = Counter()
    rows = []
    hulls = {}
    last = (-1,)
    with gzip.open(BASE / "open_leaves.csv.gz", "rt") as f:
        need(next(f).strip() == "i,part,path,cap_1e13,x0,x1,L0,L1,s0,s1,delta0,delta1", "header")
        for line in f:
            i, j, path, cap, *r = map(int, line.split(","))
            key = (i, j, path)
            need(key > last and 0 <= j <= 13 and path > 0 and 1724404 <= cap <= 1999457, "leaf id")
            last = key
            x, X, l, L, s, S, d, D = r
            need(
                i * (U // 256) <= x < X <= (i + 1) * (U // 256)
                and j * (U // 16) <= l < L <= (j + 1) * (U // 16)
                and 0 < s < S <= U
                and 42 * U < 1000 * d < 1000 * D < 78 * U,
                "leaf limits",
            )
            need(all(v % 2 == 0 and int(float(v)) == v for v in r), "exact double inputs")
            rows.append(tuple(r))
            stat[i] += 1
            caps[i] = max(caps[i], cap)
            for k, t in fragments(i, project(*r)):
                if k not in hulls:
                    hulls[k] = list(t)
                else:
                    for m, z in enumerate(t):
                        hulls[k][m] = (min if m % 2 == 0 else max)(hulls[k][m], z)
    for r in bins:
        i = int(r["i"])
        need(
            r["m"] == r["ell"] == "1"
            and stat[i] == int(r["leaves"])
            and caps[i] == int(r["cap_1e13"]),
            "parent census",
        )
    need(
        len(rows) == 220479 and len(set(rows)) == len(rows) and max(caps.values()) == 1999457,
        "distinct leaves",
    )
    return rows, [(k + tuple(v)) for k, v in sorted(hulls.items())]


def audit(rows, hulls, results):
    need(len(results) == len(hulls) == len(set(tuple(t[:4]) for t in hulls)), "hull count")
    boxes = {}
    for t, out in zip(hulls, results):
        i, j, k, w, *v = t
        idx, tests, fail, splits, pruned, real, imag, atlas, contracts, unresolved = out
        need(idx == len(boxes) and unresolved == 0 and min(out) >= 0, "incomplete")
        need(
            1 + splits == pruned + real + imag + atlas and fail <= tests and contracts <= tests,
            "split census",
        )
        boxes[i, j, k, w] = v
    counts = Counter()
    for r in rows:
        i = r[0] * 256 // U
        n = 0
        for key, t in fragments(i, project(*r)):
            bound = boxes[key]
            need(all(bound[j] <= t[j] < t[j + 1] <= bound[j + 1] for j in range(0, 8, 2)), "gap")
            n += 1
        need(n >= 1, "missing leaf")
        counts[i] += 1
    print(
        "PASS exact cover",
        sum(counts.values()),
        "unique leaves",
        len(boxes),
        "hulls",
        len(counts),
        "bins",
    )
    print("Closed by bin", sorted(counts.items()))
    return counts


