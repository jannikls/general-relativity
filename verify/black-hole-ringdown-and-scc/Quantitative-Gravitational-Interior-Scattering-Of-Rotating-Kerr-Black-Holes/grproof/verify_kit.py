"""Metric helpers extracted from grproof.verify_kit."""
if not __debug__: raise SystemExit("Unoptimized Python required")
from itertools import product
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
    values = [sp.simplify(sum(inv[a, d] * (dg(d, c, b) + dg(d, b, c) - dg(b, c, d))
                              for d in range(4)) / 2)
              for a, b, c in product(range(4), repeat=3)]
    return sp.Array(values, (4, 4, 4))


