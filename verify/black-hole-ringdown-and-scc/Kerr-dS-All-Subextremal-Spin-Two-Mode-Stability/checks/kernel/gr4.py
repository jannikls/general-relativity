"""Fast rational simplifier. _metric through _contract from grproof.verify_kit."""
from itertools import product
import sympy as sp
def norm(x): return sp.cancel(sp.together(x))
def _metric(metric, coords):
    import sympy as sp
    g = sp.Matrix(metric)
    if g.shape != (4, 4) or len(coords) != 4 or g != g.T:
        raise ValueError("Expected symmetric 4D metric")
    return g, g.inv()


def christoffel(metric, coords):
    import sympy as sp
    g, inv = _metric(metric, coords)
    def dg(i, j, k):
        return g[i, j].diff(coords[k])
    values = [norm(sum(inv[a, d] * (dg(d, c, b) + dg(d, b, c) - dg(b, c, d))
                              for d in range(4)) / 2)
              for a, b, c in product(range(4), repeat=3)]
    return sp.Array(values, (4, 4, 4))


def riemann(metric, coords):
    """R^a_bcd with +d_c Gamma^a_db."""
    import sympy as sp
    conn = christoffel(metric, coords)
    def term(a, b, c, d):
        return conn[a, d, b].diff(coords[c]) + sum(
            conn[a, c, e] * conn[e, d, b] for e in range(4))
    return sp.Array([norm(term(a, b, c, d) - term(a, b, d, c))
                     for a, b, c, d in product(range(4), repeat=4)], (4,) * 4)


def _contract(R):
    import sympy as sp
    return sp.Matrix(4, 4, lambda b, d: norm(sum(R[a, b, a, d] for a in range(4))))


