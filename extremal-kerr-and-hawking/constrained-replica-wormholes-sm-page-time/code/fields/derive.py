#!/usr/bin/env python3
"""Check FIELDS.md in exact rational functions, with symbolic L and q=-i w.

Run with Python 3 and SymPy. No data, fitting, numerical samples or network.
This verifies differential identities, not the boundary conditions or analysis.
"""
from functools import lru_cache

from sympy import I, Matrix, Rational, S, cancel, diff, factor, sqrt, symbols, together


r, z, q, L, Y, Yz = symbols("r z q L Y Yz")
f = (r - 1) / r
delta = r * (r - 1)
b = 1 - z*z
g = [-f, 1/f, r**2/b, r**2*b]
A, B, C, K, p, h = symbols("A B C K p h")
# Formal r-jets through order 2, and the two independent angular symbols.
D = {v: symbols(str(v) + "_r") for v in (A, B, C, K, p, h)}
D.update({v: symbols(str(v) + "r") for v in D.values()})
idx = range(4)


def check(name, expr):
    result = cancel(together(expr))
    if result != 0:
        raise ArithmeticError(f"{name} residual: {factor(result)}")


def dr(e):
    return diff(e, r) + sum(diff(e, v)*d for v, d in D.items() if e.has(v))


def dz(e):
    return diff(e, z) + diff(e, Y)*Yz + diff(e, Yz)*(2*z*Yz - L*Y)/b


def d(i, e, linear=False):
    if i == 0:
        return q*e if linear else S.Zero
    if i == 1:
        return dr(e)
    if i == 2:
        return dz(e)
    return S.Zero


def metric(i, j):
    return g[i] if i == j else S.Zero


@lru_cache(None)
def G(i, j, k):
    return cancel((d(j, metric(i, k)) + d(k, metric(i, j))
                   - d(i, metric(j, k)))/(2*g[i]))


@lru_cache(None)
def curvature(i, j, k, l):
    return cancel(d(k, G(i, l, j)) - d(l, G(i, k, j))
                  + sum(G(i, k, m)*G(m, l, j) - G(i, l, m)*G(m, k, j)
                        for m in idx))


def perturb(odd):
    """Compute dRic and dR(v,m,v,m) by linearizing the coordinate connection."""
    H = Matrix.zeros(4)
    if odd:
        H[0, 3] = H[3, 0] = p*b*Yz
        H[1, 3] = H[3, 1] = h*b*Yz
    else:
        H[0, 0] = f*A*Y
        H[0, 1] = H[1, 0] = B*Y
        H[1, 1] = C*Y/f
        H[2, 2] = K*g[2]*Y
        H[3, 3] = K*g[3]*Y

    @lru_cache(None)
    def dg(i, j, k):
        return cancel(((d(j, H[i, k], True) + d(k, H[i, j], True)
                        - d(i, H[j, k], True))/2
                       - sum(H[i, m]*G(m, j, k) for m in idx))/g[i])

    @lru_cache(None)
    def dcurv(i, j, k, l):
        return cancel(d(k, dg(i, l, j), True) - d(l, dg(i, k, j), True)
                      + sum(dg(i, k, m)*G(m, l, j) + G(i, k, m)*dg(m, l, j)
                            - dg(i, l, m)*G(m, k, j) - G(i, l, m)*dg(m, k, j)
                            for m in idx))

    def riemann(i, j, k, l):
        return g[i]*dcurv(i, j, k, l) + sum(
            H[i, m]*curvature(m, j, k, l) for m in idx)

    ric = {(i, j): factor(sum(dcurv(m, i, m, j) for m in idx))
           for i in idx for j in idx if i <= j}
    ext = {}
    for s, leg in [(2, [1/f, 1]), (-2, [S.Half, -f/2])]:
        v = [-b, I*(s//2)]
        expr = sum(leg[i]*v[j]*leg[k]*v[l]*riemann(i, j+2, k, l+2)
                   for i in range(2) for j in range(2)
                   for k in range(2) for l in range(2))
        ext[s] = factor((r**4 if s < 0 else 1)*expr/(2*r**2*b*(2*z*Yz - L*Y)))
    return ric, ext


def along(state):
    """Derivative of a reduced expression along a first-order radial system."""
    def derivative(e):
        return factor(together(diff(e, r) + sum(diff(e, u)*du for u, du in state.items())))
    return derivative


def reduce_jets(ric, substitutions):
    for ij, expr in ric.items():
        check(f"linearized vacuum {ij}", expr.xreplace(substitutions))


def teuk(s, R, derivative, ang=L):
    d1 = derivative(R)
    check(f"Teukolsky spin {s}", delta*derivative(d1)
          + (s+1)*(2*r - 1)*d1
          + (-q**2*r**4/delta + s*q*r**2*(2*r-1)/delta - 4*s*q*r
             - ang + s*(s+1))*R)


def det(u, v, a, b):
    return factor(diff(u, a)*diff(v, b) - diff(u, b)*diff(v, a))


def test_odd():
    ric, ext = perturb(True)
    hp = (q*p - f*h/r**2)/f**2
    pp = q*h + 2*p/r + (L-2)*f*h/(q*r**2)
    check("odd angular", ric[2, 3] - (2*z*Yz-L*Y)*f*(D[h]-hp)/2)
    check("odd r-phi", ric[1, 3] + b*Yz*q*(D[p]-pp)/(2*f))
    der = along({h: hp, p: pp})
    sub = {D[h]: hp, D[p]: pp, D[D[p]]: der(pp), D[D[h]]: der(hp)}
    reduce_jets(ric, sub)
    Q = f*h/r
    Qx = cancel(f*der(Q))
    check("axial reconstruction", q*p - f*Q - r*Qx)
    check("RW", f*der(Qx) - (q**2 + f*(L/r**2-3/r**3))*Q)
    P0, H0 = symbols("P0 H0")

    def c(e):
        return e.xreplace({p: P0, h: H0, q: -q})

    flux = -L*(P0*(pp-q*h) - p*c(pp-q*h))
    check("axial symplectic flux",
          flux + L*(L-2)/q**2*(c(Q)*Qx - Q*c(Qx)))
    for s in (-2, 2):
        t = s//2
        e = q*r**2*(p + t*f*h) + (r-1)**2*D[h] + t*(delta*D[p] - p)
        e *= -I/(2*delta**2) if t > 0 else I/8
        check("odd extreme curvature", ext[s] - e)
        R = cancel(ext[s].xreplace(sub))
        teuk(s, R, der)
        a = S.One if s > 0 else S.One/16
        check("axial extreme determinant",
              det(R, der(R), h, p)/det(Q, Qx, h, p)
              + a*(L*(L-2)-3*s*q)/(4*q**2)*delta**(-s-1))
    print("axial Ricci, RW, flux and both extreme curvatures passed")


def test_even():
    ric, ext = perturb(False)
    check("even TF", b*ric[2, 2] - ric[3, 3]/b - (A-C)*(2*z*Yz-L*Y)/2)
    lam = (L-2)/2
    J = lam*r + 3*S.Half
    kp = L*B/(2*q*r**2) + C/r - (2*r-3)*K/(2*delta)
    bp = (q*(C+K) - B/r**2)/f
    cp = D[K] + q*B/f - C/delta
    same = {A: C, D[A]: D[C], D[D[A]]: D[D[C]]}
    check("even tr", ric[0, 1] + Y*q*(D[K] - kp))
    check("even tz", ric[0, 2] - Yz*f*(D[B] - bp)/2)
    check("even rz", ric[1, 2].xreplace(same) - Yz*(D[C] - cp)/2)
    first = {D[K]: kp, D[B]: bp, D[C]: cp.xreplace({D[K]: kp})}
    E = (2*b*ric[2, 2]/Y).xreplace(same).xreplace({D[D[K]]: dr(kp)}).xreplace(first)
    F = ((2*L*delta + 4*q**2*r**4 - 4*r**2 + 6*r - 3)*K/(4*delta)
         - (L + 4*q**2*r**3)*B/(4*q*r**2))
    check("polar algebraic constraint", E - F + J*C/r)
    H = cancel(F*r/J)
    der = along({K: kp.xreplace({C: H}), B: bp.xreplace({C: H})})
    sub = {}
    for symbol, expr in [(A, H), (C, H), (B, B), (K, K)]:
        sub[symbol] = expr
        sub[D[symbol]] = der(expr)
        sub[D[D[symbol]]] = der(der(expr))
    reduce_jets(ric, sub)
    Z = (r**2*K - (r-1)*B/q)/J
    Zx = cancel(f*der(Z))
    gZ = (lam*(lam+1)*r**2 + (3*lam*r+3)/2)/(r**2*J)
    check("Zerilli inverse", K - Zx - gZ*Z)
    V = f*(2*lam**2*(lam+1)*r**3 + 3*lam**2*r**2
           + 9*lam*r/2 + 9*S.One/4)/(r**3*J**2)
    check("Zerilli", f*der(Zx) - (q**2+V)*Z)
    c0 = 2*lam*(lam+1)/3
    W = c0 + 3*f/(2*r*J)
    check("RW partner", W**2 - f*diff(W, r) - c0**2 - f*(L/r**2-3/r**3))
    check("Z partner", W**2 + f*diff(W, r) - c0**2 - V)

    U, T = symbols("U T")

    def c(e):
        return e.xreplace({B: U, K: T, q: -q})

    ut, ua = 1/(2*delta), 1/r
    bt, ba = -D[C]/2 + q*B/f - C*ut/2, D[K]/2 - C*ua/2
    pt = cancel((-2*ba - (K+C/2)*2*ua).xreplace(sub))
    pa = cancel((-bt-ba + C*(ut+ua)/2).xreplace(sub))
    flux = f*r**2*(-c(H)*pt + 2*T*pa + H*c(pt) - 2*K*c(pa))
    check("polar symplectic flux", flux - L*(L-2)/4*(c(Z)*Zx - Z*c(Zx)))
    for s in (-2, 2):
        e = -(A + s*B + C)*(1/(4*delta) if s > 0 else delta/16)
        check("even extreme curvature", ext[s] - e)
        R = cancel(ext[s].xreplace(sub))
        teuk(s, R, der)
        a = S.One if s > 0 else S.One/16
        check("polar extreme determinant",
              det(R, der(R), K, B)/det(Z, Zx, K, B)
              - a*(L*(L-2)+3*s*q)/16*delta**(-s-1))
    print("polar Ricci, Zerilli, Darboux, flux and both extreme curvatures passed")


def test_matter():
    U, V, k = symbols("U V k")
    # D_x U = V for the scalar and either photon polarization.
    for s in (0, 1):
        der = along({U: V/f, V: (q**2/f + L/r**2 + (1-s*s)/r**3)*U})
        if s == 0:
            teuk(0, U/r, der)
        else:
            for spin, R in [(1, (q*U + V)/(f*r)), (-1, r*(q*U - V))]:
                teuk(spin, R, der)
                check("Maxwell determinant", det(R, der(R), U, V)
                      + L*delta**(-spin-1))
    # Here U,V are the two spinor components.
    W = k*sqrt(delta)/r**2
    der = along({U: (W*V - q*U)/f, V: (W*U + q*V)/f})
    for sign in (-1, 1):
        field = U + sign*V
        check("spinor partner", f*der(f*der(field))
              - (W**2 + sign*f*diff(W, r) + q**2)*field)
    teuk(-S.Half, U, der, k*k-S.One/4)
    teuk(S.Half, V/sqrt(delta), der, k*k-S.One/4)
    print("scalar, photon, Weyl partners and signed radial equations passed")


if __name__ == "__main__":
    for i in idx:
        for j in idx:
            check("background vacuum", sum(curvature(k, i, k, j) for k in idx))
    test_matter()
    test_odd()
    test_even()
