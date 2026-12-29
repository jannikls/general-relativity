"""Exact finite-degree attainment for the reduced elastic nulls.

For N <= 32 put x_j = delta^(2(N-j)), w_j = delta^(j^2-1) v_j.
After division by delta^(2Nk-k^2-1), row k sees block j with factor
delta^((j-k)^2). Row 1 is the exchange K, with rescaled target 1.
Keep each A amplitude v_j at 1. The square B system has invertible
diagonal blocks with positive limiting weights. The norm calculation
below certifies positivity at an explicit *rational* delta, uniformly
in N. It avoids solving a huge ill-conditioned floating-point system.
"""
from fractions import Fraction as Q
from functools import cache
from math import comb

# Block k starts at k=2. Entries are B Jacobi degrees J-4.
BASES = (
    (0,),
    (0, 2),
    (0, 3),
    (0, 2, 4),
    (0, 3, 5),
    (0, 3, 4, 6),
    (0, 4, 5, 7),
    (0, 3, 4, 6, 8),
    (0, 5, 6, 7, 9),
    (0, 3, 6, 7, 8, 10),
    (0, 6, 7, 8, 9, 11),
    (0, 3, 6, 8, 9, 10, 12),
    (0, 7, 8, 9, 10, 11, 13),
    (0, 3, 6, 8, 10, 11, 12, 14),
    (0, 8, 9, 10, 11, 12, 13, 15),
    (0, 3, 8, 9, 10, 12, 13, 14, 16),
    (0, 9, 10, 11, 12, 13, 14, 15, 17),
    (0, 3, 8, 10, 11, 12, 14, 15, 16, 18),
    (0, 3, 4, 5, 11, 12, 13, 14, 15, 19),
    (0, 2, 5, 8, 10, 12, 13, 14, 16, 18, 20),
    (0, 11, 12, 13, 14, 15, 16, 17, 18, 19, 21),
    (0, 5, 10, 13, 14, 15, 16, 17, 18, 19, 20, 22),
    (0, 5, 13, 14, 15, 16, 17, 18, 19, 20, 21, 23),
    (0, 5, 10, 13, 14, 16, 17, 18, 19, 20, 21, 22, 24),
    (0, 5, 13, 14, 15, 16, 18, 19, 20, 21, 22, 23, 25),
    (0, 3, 5, 10, 12, 16, 17, 18, 19, 20, 22, 23, 24, 26),
    (0, 5, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 27),
    (0, 5, 10, 12, 15, 16, 17, 18, 20, 21, 22, 24, 25, 26, 28),
    (0, 13, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 29),
    (0, 5, 12, 15, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30),
    (0, 5, 15, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31),
)


@cache
def column(k, channel, J):
    """Degree-k crossing differences at x=1. K has the opposite orientation."""
    if k == 1:
        return ((21 if channel == "B" else 0) - J*(J+1),)
    ell = 4 if channel == "B" else 0
    d = [comb(J-ell, t) * comb(J+ell+t, t) for t in range(k+1)]

    def f(i):
        if channel == "B":
            return d[k-i]
        return sum((-1)**(k-t) * comb(k-t, i) * d[t] for t in range(k-i+1))

    return tuple(f(i) - f(k-i) for i in range((k+1)//2))


def inverse(matrix):
    n = len(matrix)
    eye = [[int(i == j) for j in range(n)] for i in range(n)]
    a = [list(map(Q, row + e)) for row, e in zip(matrix, eye, strict=True)]
    for j in range(n):
        i = next(i for i in range(j, n) if a[i][j])
        a[j], a[i] = a[i], a[j]
        a[j] = [v / a[j][j] for v in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                a[i] = [u - a[i][j]*v for u, v in zip(a[i], a[j], strict=True)]
    assert [row[:n] for row in a] == eye
    return [row[n:] for row in a]


def dot(row, col):
    return sum(a*b for a, b in zip(row, col, strict=True))


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert len(BASES) == 31
    nodes = [(1, "B", 4)]
    weights = [Q(1)]
    inv_norm = Q(1)
    assert column(1, "B", 4) == (1,)
    for k, basis in enumerate(BASES, 2):
        m = (k+1)//2
        assert len(basis) == m and min(basis) >= 0
        assert max(basis) == (0 if k == 2 else k-1)
        J = 2 * (k//2 + 1)
        assert k < J <= k+2
        a = column(k, "A", J)
        b = [column(k, "B", r+4) for r in basis]
        matrix = [list(row) for row in zip(*b, strict=True)]
        inv = inverse(matrix)
        inv_norm = max(inv_norm, *(sum(map(abs, row)) for row in inv))
        v = [-dot(row, a) for row in inv]
        assert min(v) > 0
        assert all(dot(row, v) == -u for row, u in zip(matrix, a, strict=True))
        nodes.append((k, "A", J))
        nodes.extend((k, "B", r+4) for r in basis)
        weights.extend([Q(1)] + v)

    # Every prefix has no larger off-diagonal row sum or inverse norm.
    norm = 0
    for k in range(1, 33):
        cols = [column(k, c, J) for j, c, J in nodes if j != k]
        norm = max(norm, *(sum(map(abs, row)) for row in zip(*cols, strict=True)))
    assert len(nodes) == len(weights) == 303
    for N in range(2, 33):
        for j in range(1, N+1):
            for k in range(1, N+1):
                assert 2*(N-j)*k + j*j-1 - (2*N*k-k*k-1) == (j-k)**2

    # Perturbation bound for all B weights. A weights stay fixed.
    lo, hi = min(weights), max(weights)
    assert lo > Q(1, 5) and hi < 5*10**20
    assert inv_norm < 3 and norm < 15*10**23
    delta = Q(1, 2**160)
    eta = delta * inv_norm * norm
    assert 0 < eta < 1 and eta*hi/(1-eta) < lo/2
    print(f"least v = {float(lo):.6g}, largest v = {float(hi):.6g}, "
          f"off-block norm = {norm}, inverse norm = {float(inv_norm):.6g}, "
          f"relative bound = {float(eta*hi/((1-eta)*lo)):.6g}")
    print("Elastic circuits: 31 positive blocks, 303 nodes at N=32, "
          "Jmax=N+3 attained for N=3..32, delta=2^-160")
    return True


if __name__ == "__main__":
    check()
