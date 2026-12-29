"""Exact vacuum Teukolsky recurrence check. Run with python3 -B teukolsky_anchor.py.

S. A. Teukolsky, ApJ 185, 635 (1973), pp. 640–641, (4.7)–(4.10).
E. W. Leaver, Proc. R. Soc. Lond. A 402, 285 (1985), (15)–(20).
The source equations are transcribed here. No FLINT, tables or chart inputs.
"""
if not __debug__:
    raise RuntimeError("Assertions required")

import sympy as sp
import algebra
import ode

i = sp.I
r, a, w, m, A, u, k = sp.symbols("r a w m A u k")
s = -2


def check(expr):
    residual = sp.cancel(expr)
    assert residual == 0, residual


def separate():
    # Boyer–Lindquist, M=1. The field in Table 1 is rho^(-4) psi_4.
    # Applying (4.7) to (4.8) replaces the t and phi derivatives by
    # their Fourier multipliers. With u=cos(theta), the polar divergence
    # sin(theta)^(-1) d_theta(sin(theta) d_theta) becomes d_u(Q d_u).
    dt, dp = -i*w, i*m
    D, Q = r**2-2*r+a**2, 1-u**2
    R, S = sp.Function("R")(r), sp.Function("S")(u)
    theta = sp.Symbol("theta")
    polar = S.subs(u, sp.cos(theta))
    divergence = sp.diff(sp.sin(theta)*polar.diff(theta), theta)/sp.sin(theta)
    divergence = sp.expand(divergence).subs(sp.sin(theta)**2, 1-sp.cos(theta)**2)
    check(divergence-sp.diff(Q*S.diff(u), u).subs(u, sp.cos(theta)))
    master = (
        ((r**2+a**2)**2/D-a**2*Q)*dt**2
        + 4*a*r/D*dt*dp + (a**2/D-1/Q)*dp**2
        - D**(-s)*sp.diff(D**(s+1)*R.diff(r), r)/R
        - sp.diff(Q*S.diff(u), u)/S
        - 2*s*(a*(r-1)/D+i*u/Q)*dp
        - 2*s*((r**2-a**2)/D-r-i*a*u)*dt
        + s**2*u**2/Q-s
    )
    # Split -master by variable, fixing the additive constant so that
    # the angular potential at the equator is s + A - m^2.
    radial = angular = sp.S.Zero
    for term in sp.Add.make_args(sp.expand_mul(-master)):
        assert not (term.has(r) and term.has(u)), term
        if term.has(u):
            angular += term
        else:
            radial += term
    shift = s+A-m**2-angular.subs(S, 1).doit().subs(u, 0)
    radial = sp.cancel((radial-shift)*R)
    angular = sp.cancel((angular+shift)*S)
    check(master+radial/R+angular/S)

    # Leaver's 2M=1 variables and derivative factors in (16),(17).
    x, j, v = r/2, a/2, 2*w
    delta = x*x-x+j*j
    potential = (((x*x+j*j)**2*v*v-2*j*m*v*x+j*j*m*m
                  + i*s*(j*m*(2*x-1)-v*(x*x-j*j)))/delta
                 + 2*i*s*v*x-j*j*v*v-A)
    check(radial-4*delta*R.diff(r, 2)-2*(s+1)*(2*x-1)*R.diff(r)-potential*R)
    check(angular-sp.diff(Q*S.diff(u), u)
          - ((j*v*u)**2-2*j*v*s*u+s+A-(m+s*u)**2/Q)*S)

    K = (r*r+a*a)*w-a*m
    lam = A+(a*w)**2-2*m*a*w
    coeffs = algebra.radial_operator(D, D.diff(r), K, r, w, lam)
    check(radial-sum(v*R.diff(r, n) for n, v in enumerate(reversed(coeffs))))
    return coeffs, angular, S


def conjugate(coeffs, variable, f):
    # f is the logarithmic derivative of the prefactor.
    d, p, q = coeffs
    return tuple(map(sp.cancel, (d, p+2*d*f, q+p*f+d*(f.diff(variable)+f*f))))


def row(coeffs, variable, power):
    # Operator on x^power divided by x^power, also for nonintegral power.
    d, p, q = coeffs
    return d*power*(power-1)/variable**2+p*power/variable+q


def radial_check(coeffs):
    x, b, j, y = sp.symbols("x b j y")
    spin = sp.sqrt(1-b*b)
    change = {r: x+1-b, a: spin}
    D, p1, p0 = (v.subs(change) for v in coeffs)
    K = ((r*r+a*a)*w-a*m).subs(change)
    f = 2*D.diff(x)/D-i*K/D+2*i*w
    transformed = conjugate((D, p1, p0), x, f)
    t, d, p, u0 = ode.radial_parameters(m, b, w, A, spin, i)
    check(t-2*i*w)
    check(d-2*b)
    # Rows of the bilateral series, including the two off-diagonals.
    L = lambda h: t*(h-2*t)
    U = lambda h: (h+1)*(p-d*h)
    check(row(transformed, x, k)
          - U(k-1)/x-ode.diagonal(k, t, d, u0)-L(k+1)*x)
    for sign in (-1, 1):
        h = j+sign/y
        F = ode.coupling(t, d, p, j, sign)
        check(sum(v*y**n for n, v in enumerate(F, 1))-y**4*U(h-1)*L(h))


def angular_check(angular, S):
    # Extract the three derivative coefficients before gauging (18).
    y = sp.Symbol("y")
    c = a*w
    coeffs = tuple(sp.diff(angular, S.diff(u, n)) for n in (2, 1, 0))
    check(angular-sum(v*S.diff(u, n) for n, v in enumerate(reversed(coeffs))))
    # |m-s|=m+2, |m+s|=2-m for both tracked sectors.
    f = c+(m+2)/(2*(1+u))-(2-m)/(2*(1-u))
    transformed = tuple(v.subs(u, y-1) for v in conjugate(coeffs, u, f))
    V, Z = ode.angular_parameters(m, c, A)
    def entries(n):
        return ode.angular_row(n, m, c, V, Z)
    # Leaver (19)–(20) use minus the transformed differential operator.
    check(-row(transformed, y, k)
          - entries(k-1)[0]/y-entries(k)[1]-entries(k+1)[2]*y)
    check(entries(0)[2])
    check(entries(0)[1].subs({a: 0, A: 2*3-s*(s+1)}))


def run():
    coeffs, angular, S = separate()
    radial_check(coeffs)
    angular_check(angular, S)
    print("SymPy Teukolsky (4.7), s=-2, Leaver (16)-(17), radial and angular recurrence rows checked")


if __name__ == "__main__":
    run()
