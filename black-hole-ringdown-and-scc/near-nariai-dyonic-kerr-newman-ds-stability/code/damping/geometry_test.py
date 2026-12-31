"""Exact coframe test with scaled chart checks. Run with python3.12 -B geometry_test.py.

All coefficients are in a rational function field subject to s² - t² = 1.
Here t is the angular boost parameter, l = 1/rho, R = r/rho², C = cot(theta).
The basis is (x, dr, dtheta, y) in GEOMETRY §4, in Boyer–Lindquist coordinates.
"""
import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  GRPROOF_LOCAL_MAX_THREADS="2")

import sympy as sp

s, t, l, R, C, E, J, Jp, G, Gp = sp.symbols("s t l R C E J Jp G Gp")
H = E**2 - J**2
Y = E**2 + G**2
relation = s**2 - t**2 - 1
rows = sp.eye(4)
x, dr, dth, y = [rows.row(i) for i in range(4)]
checks = 0
mutations = []


def vanish(expr):
    """Polynomial division by the only needed boost relation."""
    num, den = sp.cancel(expr).as_numer_denom()
    if not den.is_number and sp.rem(den, relation, s) == 0:
        raise ArithmeticError("Denominator vanishes on the boost quadric")
    return num == 0 or sp.rem(num, relation, s) == 0


def check(label, residual, *, negative=False):
    global checks
    ok = all(vanish(term) for term in residual)
    if ok == negative:
        raise ArithmeticError(f"Unexpected result for {label} (negative={negative})")
    if negative:
        mutations.append(label)
    else:
        checks += len(residual)


def wedge(a, b):
    return a.T * b - b.T * a


# Differentiate only the coefficients of the coframe. The two 1-forms x,y
# have a separate, nonzero exterior derivative.
def radial(f):
    return -R*t**2/s*f.diff(s) - R*t*f.diff(t) - R*l*f.diff(l) + Jp*f.diff(J)


def polar(f):
    return C*t**2*(s*f.diff(s) + l*f.diff(l)) + C*t*s**2*f.diff(t) + Gp*f.diff(G)


dx = -2*t*C*l*wedge(dth, y + t/l*x)
dy = C*wedge(dth, y) + 2*R*wedge(dr, y + t/l*x)


def exterior(f, *, dx0=dx, dy0=dy):
    return (wedge(dr, radial(f)) + wedge(dth, polar(f))
            + f[0]*dx0 + f[3]*dy0)


def test_coframe():
    a0 = s*E*x - J/(s*H)*dr
    a1 = -s*J*x + E/(s*H)*dr
    a2 = G/(l*Y)*dth - E*l*y
    a3 = E/(l*Y)*dth + G*l*y
    b0, b1, b2, b3 = s*a0-t*a2, a1, s*a2-t*a0, a3
    frame = sp.Matrix.vstack(b0, b1, b2, b3)
    metric = sp.diag(-s**2*H, 1/(s**2*H), 1/(Y*l**2), Y*l**2)
    V = sp.Matrix([[E/H, s**2*J, t*l*G, -E*t/(l*Y)]])
    check("orthonormality", frame.T*sp.diag(-1, 1, 1, 1)*frame - metric)
    check("dual V", frame*V.T-sp.eye(4).col(0))
    check("closedness", exterior(b0))

    # Verify the intermediate two-forms independently of the direct
    # differentiation of the boosted spatial coframe below.
    e01, e23 = wedge(a0,a1), wedge(a2,a3)
    check("da0", exterior(a0) - (R*t**2*E/s*e01 - t**2*C*wedge(dth,a0)
                                - 2*t*C*l*s*E*e23))
    check("da1", exterior(a1) - ((s*Jp-R*t**2*J/s)*e01 - t**2*C*wedge(dth,a1)
                                + 2*t*C*l*s*J*e23))
    check("da2", exterior(a2) - (R*wedge(dr,a2) + 2*R*t*E*e01
                                - s**2*E*C*l*e23))
    check("da3", exterior(a3) - (R*wedge(dr,a3) - 2*R*t*G*e01
                                + (Gp+s**2*G*C)*l*e23))

    # Compute the Lie derivative directly in the BL basis, independently
    # of the intermediate da_i equations in GEOMETRY.
    flow = sp.Matrix.vstack(*(V*exterior(b) for b in (b1, b2, b3)))
    w2 = R*J + t*C*l*G
    w1 = s**2*Jp - t**2*w2
    w3 = s**2*w2 + t*l*Gp
    w13 = s*t*(t*C*l*J - R*G)
    coeff = sp.Matrix([[w1, 0, 2*s*t**2*C*l*J],
                       [0, w2, 0],
                       [-2*s*t*R*G, 0, w3]])
    check("Lie derivative", flow - coeff*frame[1:, :])
    W = sp.Matrix([[w1, 0, w13], [0, w2, 0], [w13, 0, w3]])
    check("symmetric part", coeff + coeff.T - 2*W)
    div0 = (radial(V[1]) + 2*R*V[1] + polar(V[2]) + (1-2*t**2)*C*V[2])
    check("density divergence", [div0 - W.trace()])

    check("drop dx", exterior(b0, dx0=sp.zeros(4)), negative=True)
    check("reverse dy", exterior(b0, dy0=-dy), negative=True)
    check("wrong radial boost", V*exterior(a1+2*s*J*x) - flow.row(0), negative=True)
    check("wrong second boost", V*exterior(s*a2+t*a0) - flow.row(1), negative=True)
    check("lose third derivative", [div0-w1-w2], negative=True)
    check("lose G derivative", [div0-w1-w2-s**2*w2], negative=True)
    check("omit radial spin", [coeff[0, 2]-2*w13], negative=True)
    check("reverse W13", [coeff[0, 2]+coeff[2, 0]+2*w13], negative=True)


def test_regularization():
    beta = sp.Symbol("beta")
    Cstar = (1-beta**2)/H
    P = (1 + J**2*Cstar)/(E-beta*J)
    Q = beta*P+J*Cstar
    check("regular quotients", [H*P-E-beta*J, H*Q-J-beta*E])
    check("wrong exit sign", [H*P-E+beta*J], negative=True)

    r, r0, h, M, a, charge = sp.symbols("r r0 h M a charge")
    A = r**2+a**2
    numerator = E**2*A - (A*(1-h*r**2)-2*M*r+charge)
    remainder = numerator.subs(r, r0) + (r-r0)*numerator.diff(r).subs(r, r0)
    T = h*(r**2+2*r*r0+3*r0**2+a**2)+E**2-1
    check("quartic division", [numerator - remainder - (r-r0)**2*T])
    check("drop spin in quartic", [numerator-remainder-(r-r0)**2*(T-h*a**2)],
          negative=True)


def test_charts():
    # Order t*, r, theta, psi with psi = phi_* + omega t_*.
    # S is sin²(theta). Work first with S,Theta,Xi,A independent.
    a,S,Y,Xi,A,D,b=sp.symbols("a S Y Xi A D b")
    U=A-a**2*S
    dt,dr,dth,dp=[rows.row(i) for i in range(4)]
    l1=dt-a*S*dp/Xi
    l2=A*dp/Xi-a*dt
    L=A*dt+a*Xi*dp
    R=Xi*dp+a*S*dt
    def outer(u):
        return u.T*u
    def sym(u,v):
        return u.T*v+v.T*u
    hs=(1-b**2)/D
    g=(-D/U*outer(l1)+b*sym(l1,dr)+U*hs*outer(dr)
       +U/Y*outer(dth)+Y*S/U*outer(l2))
    ig=(-hs*outer(L)+b*sym(L,dr)+D*outer(dr)+Y*outer(dth)+outer(R)/(Y*S))/U
    check("dual in regular coordinates",g*ig-sp.eye(4))
    check("density",[g.det()+U**2*S/Xi**2])
    h=sp.Symbol("h")
    substitutions={Y:1+h*a**2*(1-S),Xi:1+h*a**2}
    check("disk metric",[(Y*A**2/(U*Xi**2)-U/Y
          -S*a**2*(Xi-h*A)*(Y*A+Xi*U)/(U*Y*Xi**2)).subs(substitutions)])
    check("disk cometric",[((Xi**2-Y**2)/S-h*a**2*(Xi+Y)).subs(substitutions)])
    check("reverse radial cross term",g*(ig-2*b*sym(L,dr)/U)-sp.eye(4),negative=True)
    check("omit angular cap correction",[(Y*A**2/(U*Xi**2)-U/Y).subs(substitutions)],
          negative=True)


def test_scaled():
    # Match the scaled rotating and de-singularized block formulas against
    # a direct transformation of (G2). No horizon divisions are made.
    a,S,h,r,r0,d,dy,y0=sp.symbols("a S h r r0 delta dy y0")
    Xi=1+h*a*a
    Y=Xi-h*a*a*S
    A=r*r+a*a
    A0=r0*r0+a*a
    U=A-a*a*S
    om=a*Xi/A0
    az=Xi-a*om*S
    B=a*(r+r0)*(dy-y0)/A0
    change={dy:y0+(r-r0)/d}
    check("scaled second form",[(A*om/Xi-a)/d-B.subs(change)])
    check("scaled principal radial",[(a*Xi-A*om)/d+Xi*B.subs(change)])
    check("scaled angular correction",[(az**2-Y**2)/(Y*S)-(h*a*a-a*om)*(az+Y)/Y])
    check("corotation lost",[(a*Xi-A*om)/d],negative=True)
    check("angular remainder lost",[(az**2-Y**2)/(Y*S)],negative=True)
    E,J,b,C=sp.symbols("E J b C")
    P=(1+J**2*C*A)/(E-b*J)
    Q=b*P+J*C*A
    check("scaled Q",[Q-(b+E*J*C*A)/(E-b*J)])
    check("Q sign",[Q-(b-E*J*C*A)/(E-b*J)],negative=True)
    Vt=(A*P-(a*d)**2*S*E/Y)/U
    Vphi=a*Xi*(P/d-d*E/Y)/U-om*Vt/d
    check("scaled Vphi",[Vphi-Xi*(-B.subs(change)*P-d*a*(1-a*a*S/A0)*E/Y)/U])


if __name__ == "__main__":
    test_coframe()
    test_regularization()
    test_charts()
    test_scaled()
    print(f"PASS geometry exact scalar entries={checks}, negative controls={len(mutations)}")
    print("REJECTED " + ", ".join(mutations))
