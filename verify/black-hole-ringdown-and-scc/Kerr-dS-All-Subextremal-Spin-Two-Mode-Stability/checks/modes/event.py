"""Verify the explicit event-side multiplier by expansion over the integers.

Run with python3 -B event.py using SymPy. All five variables are nonnegative.
Here x=z-1, s=Z-z, c=t-Z, and E=L(Z)-2t-A/(2Z). Z denotes the seam.
The differential operator is d/dz at fixed Z, t, A, E.
"""
from sympy.polys.domains import ZZ
from sympy.polys.rings import ring

_, x, s, c, A, E = ring("x,s,c,A,E", ZZ)


def derivative(poly):
    return poly.diff(x) - poly.diff(s)


z = 1 + x
Z = z + s
t = Z + c
mu = z * x * (t - z)
H = 2 * mu + s * derivative(mu)
d = 2 * z * Z
Ln = A * (2 * Z - z) + d * (2 * t + 3 * s + E)
assert derivative(Z) == derivative(t) == 0
assert derivative(Ln)*d - Ln*derivative(d) == -4*Z**2*(A+3*z**2)

# w=N/D satisfies w < H/s for s>0.
N = 5 * H * s * Ln
D = 6 * H * d + 5 * s**2 * Ln
assert H*D-s*N == 6*H**2*d

# R is Z*d^2*D^2 times 2sLw - w^2 + 2 mu s L' - mu w'.
R = Z * (2*s*Ln*N*D*d
         - (N*N + mu*(derivative(N)*D-N*derivative(D)))*d*d
         + 2*mu*s*(derivative(Ln)*d-Ln*derivative(d))*D*D)

for name, poly in [("H", H), ("D", D), ("cleared Riccati remainder", R)]:
    assert poly and all(value > 0 for value in poly.values())
    assert any(index[3:] == (0, 0) for index in poly)
    print(f"{name} has {len(poly)} positive coefficients, minimum {min(poly.values())}")
assert len(R) == 2628
from pathlib import Path
expected = "".join(",".join(map(str, (*idx,val)))+"\n" for idx,val in sorted(R.items()))
assert expected == Path(__file__).with_name("multiplier.csv").read_text()
print("PASS")
