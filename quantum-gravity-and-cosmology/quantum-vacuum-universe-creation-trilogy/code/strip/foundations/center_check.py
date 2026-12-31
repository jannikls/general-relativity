"""Independent symbolic and rational checks for CENTER.md. No network or files."""
from fractions import Fraction as Q

import sympy as sp


def exact(expr):
    if sp.simplify(expr) != 0:
        raise ArithmeticError(str(sp.factor(expr)))


def need(ok):
    if not ok:
        raise ArithmeticError("failed centered inequality")


def geometric_identities():
    R, E, U, P, X, Y, W, H, J, K, V, Vp = sp.symbols(
        "R E Ru Rz pu pz wu wz Ruu Rzz V Vp"
    )
    Ruz = E * (V * R**2 - 1) / (4 * R) - U * P / R
    wuz = (E + 4 * U * P) / (4 * R**2) - X * Y
    puz = -(U * Y + P * X) / R - E * Vp / 8

    def du(g):
        return sum(sp.diff(g, x) * z for x, z in
                   [(R, U), (U, J), (P, Ruz), (E, 2 * W * E), (V, Vp * X)])

    def dz(g):
        return sum(sp.diff(g, x) * z for x, z in
                   [(R, P), (P, K), (U, Ruz), (E, 2 * H * E), (V, Vp * Y)])

    Cu = J - 2 * W * U + R * X**2
    Cz = K - 2 * H * P + R * Y**2
    dzCu = du(Ruz) - 2 * wuz * U - 2 * W * Ruz + P * X**2 + 2 * R * X * puz
    duCz = dz(Ruz) - 2 * wuz * P - 2 * H * Ruz + U * Y**2 + 2 * R * Y * puz
    exact(dzCu + P * Cu / R)
    exact(duCz + U * Cz / R)

    m = R * (1 + 4 * U * P / E)
    mx = (dz(m) - du(m)).subs({J: J - Cu, K: K - Cz})
    Rt, Rx, pt, px = U + P, P - U, X + Y, Y - X
    exact(mx - R**2 * (V * Rx + ((pt**2 + px**2) * Rx - 2 * Rt * pt * px) / E))
    exact(4 * Ruz - E * R * (V - m / R**3))
    exact(4 * wuz - E * m / R**3 + pt**2 - px**2)
    psi = sp.Symbol("psi")
    exact(4 * (psi * Ruz + R * puz + U * Y + P * X)
          - E * R * ((V - m / R**3) * psi - Vp / 2))

    A, dA, v, dv, pi, drp = sp.symbols("A dA v dv pi drp")
    k = dv + R * pi * drp
    dm = (1 + v**2 - A) + R * (2 * v * dv - dA)
    rho = pi**2 + A * drp**2 + V
    ham = (1 - A + v**2) / R**2 - dA / R + 2 * k * v / R - rho
    exact(dm - R**2 * (rho - 2 * v * pi * drp) - R**2 * ham)

    shell = {E: 1, W: k / 2, H: k / 2, U: (v - sp.sqrt(A)) / 2,
             P: (v + sp.sqrt(A)) / 2, X: (pi - sp.sqrt(A) * drp) / 2,
             Y: (pi + sp.sqrt(A) * drp) / 2}
    acc = dA / 2 + 4 * Ruz.subs(shell)
    shell.update({J: (acc + dA / 2 - 2 * dv * sp.sqrt(A)) / 4,
                  K: (acc + dA / 2 + 2 * dv * sp.sqrt(A)) / 4})
    exact((Cz - Cu).subs(shell))
    exact(2 * (Cz + Cu).subs(shell) + R * ham)


def core_identities():
    a, ell = sp.symbols("a ell", positive=True)
    D = sp.sqrt(4 - ell**2 + ell**2 * a**6)
    da = -D / (ell * a**2)
    dda = sp.diff(da, a) * da
    pi = sp.sqrt(12 - 3 * ell**2) / (ell * a**3)
    exact(-3 * dda / a - (2 * pi**2 - 3))
    exact(dda / a + 2 * (da / a)**2 - 3)
    exact(sp.diff(a**3 * pi, a))
    h = a**2 / D
    exact(sp.diff(h, a) - a / D - a * (4 - ell**2 - 2 * ell**2 * a**6) / D**3)
    exact(ell * da * h + 1)
    exact(sp.diff(sp.asinh(ell * a**3 / sp.sqrt(4 - ell**2)) / 3, a)
          .subs(ell, 1) - (ell * a**2 / D).subs(ell, 1))


def positive_series(ell, digits):
    # D^-1 = (1/2) sum c_n [ell^2(1-a^6)/4]^n.
    y = ell**2 / 4
    term = Q(1, 4)
    lower = Q(0)
    for n in range(220):
        lower += term
        term *= y * Q(3 * (2 * n + 1), 2 * (3 * n + 4))
    upper = lower + term / (1 - y)
    need(upper - lower < Q(1, 2**400))
    need(Q(digits) < lower < upper < Q(digits) + Q(1, 10**(len(digits) - 2)))
    need(Q(1, 5) < lower < upper < Q(2, 5))
    print(f"J({ell}) = {digits}... [exact rational tail < 2^-400]")


def sample_tests():
    need(Q(13, 3) * Q(9, 20)**2 == Q(351, 400) < 1)
    need(Q(13, 3) * Q(9, 20)**3 / 2048 < Q(1, 4096))
    need(4 * Q(1, 50)**3 / Q(1, 100) < 1)
    for a, x, left in [(Q(1, 3), Q(1, 8), 0), (Q(3, 5), Q(21, 100), Q(1, 50))]:
        for margin in ([x - left] if left else []) + [Q(2, 5) - x]:
            need(margin > 0 and 12 * margin**2 > (1 - a**2)**2)
        need(x > 0 and 3 * x**2 > a**4)


if __name__ == "__main__":
    geometric_identities()
    core_identities()
    sample_tests()
    positive_series(Q(1),
        "0.27809159812711779968091598648312101267053500542475381305257275859779414837872954847389740")
    positive_series(Q(1, 2048),
        "0.25000000558793566180732112883488171057669707166168765949654943155638691563177681619305324")
    print("Centered constraints, propagation, mass, homogeneous evolution, trapping margins OK")
