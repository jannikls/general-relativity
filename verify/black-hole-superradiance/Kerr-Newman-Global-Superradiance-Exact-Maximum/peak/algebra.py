if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Additional exact checks for the two radial systems and their boundary data."""

from fractions import Fraction as F
import sympy as sp

__author__ = "Jannik Schilling"


def need(p):
    if not p:
        raise ValueError(p)


def check():
    def zero(p):
        need(sp.expand(p) == 0)

    X, H, v, x, g, G, c, b, a, d, nu, la = sp.symbols("X H v x g G c b a d nu la")
    l = X + 2 * b
    r = 1 + b + X
    t = 2 * r - c
    D = a - (2 + 2 * b - c) * x
    L = 2 * x * X - D
    s = x * x
    mu = s * (1 + d) - g * g
    w = x + sp.I * g
    z = X + H * v
    R = r + H * v
    J = L + 2 * x * H * v
    T = t + 2 * H * v
    # Multiply the scaled Riccati equation by (rho+2b)^2.
    A = la + s * (d * r * r - t) + g * g * t - 2 * sp.I * G * x * (r * r + t + a * a * nu)
    B = 2 * H * (s * (d * r - 1) + g * g) - 4 * sp.I * G * x * H * (r + 1)
    C = H * H * s * d - 2 * sp.I * G * x * H * H
    h = z + 2 * b
    nom = z * h * (A + B * v + C * v**2) + g * g * t * t - L * L - 2 * sp.I * G * t * L
    nom += v * (4 * g * g * t * H - 4 * L * x * H - 2 * sp.I * G * (t * 2 * x * H + 2 * H * L))
    nom += v**2 * (4 * g * g * H * H - 4 * x * x * H * H - 8 * sp.I * G * x * H * H)
    real = z * h * (la + d * s * R**2 - (s - g * g) * T) + (g * T) ** 2 - J**2
    source = z * h * x * (R**2 + T + a * a * nu) + T * J
    zero(nom - real + 2 * sp.I * G * source)
    K = (R * R + a * a) * w - a
    K0 = -D + sp.I * (2 + 2 * b - c) * g + X * (r + 1 + b) * w
    zero((K - K0 - 2 * r * H * v * w - H**2 * v**2 * w).subs(c, 1 - b * b - a * a))
    zero(
        mu * R**2
        + la
        + a * a * w**2
        - 2 * a * w
        + 2 * sp.I * R * w
        - (
            mu * r * r
            + la
            + a * a * w * w
            - 2 * a * w
            + 2 * sp.I * r * w
            + H * v * (2 * r * mu + 2 * sp.I * w)
            + mu * (H * v) ** 2
        )
    )
    print("PASS phase and outer Taylor forcing including the scaled current")
    # Check the congruence and the charge direction.
    A0, B0, C0 = sp.symbols("A0 B0 C0")
    hess = (a / b) ** 2 * B0 - A0 * (1 / b + a * a / b**3)
    need(sp.cancel(hess - (a / b) ** 2 * (B0 - A0 * (1 / b + b / a**2))) == 0)
    f = lambda u, v: A0 * u + B0 * v + C0 * u * v
    root = sp.sqrt(1 - a * a - c)
    need(
        sp.simplify(
            sp.diff(f(root, c), c)
            - sp.diff(f(b, c), c).subs(b, root)
            + sp.diff(f(b, c), b).subs(b, root) / (2 * root)
        )
        == 0
    )
    print("PASS physical Hessian congruence and fixed-spin charge derivative")
    # For rho >=112. r/rho <= R, T>=T0, |L/h|<1 and t/h<3.
    y = F(1, 112)
    R = 1 + F("1.18") * y
    T0 = 1 / (1 + F(".36") * y)
    lo = T0 * F(104, 256) ** 2 * (F(".042") - 2 * R * y) - y * y
    hi = F("2.75") * y * y + F(116, 256) ** 2 * F(".078") * R * R + F("1e-10")
    need(lo > F(1, 400) and hi < F(1, 49) - y / 7)
    need(F(116, 256) * (R**2 + 2 * R * y + y**2) + 3 * y * y < 1)
    need(
        F(112, 20) > 5
        and F(112, 7) + F(1, 2) <= F("16.5")
        and 2 * F("1.72441e-7") * 1220 < F(".00072")
    )
    need(F(25, 4096) ** 7 * 2 / 5040 < F("1e-18"))
    print("PASS exterior barriers at 112 and Taylor exponential remainder")


if __name__ == "__main__":
    check()
