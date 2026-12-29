"""Independent exact checks of the algebra for the phase estimates. No interval libraries."""
import sympy as sp


def zero(expr, name):
    if sp.cancel(expr) != 0:
        raise ArithmeticError(name)


def check_identities():
    R, f, D, H, x = sp.symbols("R f D H x")
    d2 = 2*H-12*R**2
    K = D**2 + 2*f*D/R-2*f*d2
    q = R**2-4*R*f/D
    j = 16*R**2*f/D**2
    for target, derivative in [(q, -2*R*K/D**2), (j, 16*R**2*K/D**3),
                               (K, 2*(D**2+f*d2)/R - 2*f*D/R**2+48*R*f)]:
        zero(sp.diff(target, R) + D*sp.diff(target, f) + d2*sp.diff(target, D)
             - derivative, "critical derivative")
    F = f+D*x+d2*x**2/2-4*R*x**3-x**4
    Q0 = 4*R**2*K/D**2
    Q = Q0+(1+j)*x*(4*R+x)
    zero(((R+x)**2-q)**2-j*F-x**2*Q, "double factor")
    print("PASS critical derivatives, factor at the double zero and curvature")

    # Formal jets along r, with independent E and Δ.
    p, p1, p2, d, d1, e, e1, g, t, u, v, s, pi, lam, J = sp.symbols(
        "P P1 P2 Delta Delta1 E E1 g t u v sr2 pi l J")
    i = sp.I
    deriv = lambda a: sum(sp.diff(a, x)*y for x, y in
                          [(p,p1), (p1,p2), (d,d1), (e,e1), (u,v)])
    L1 = (g*e-d*p1/2)/p
    U = s-g**2*pi-g**2*J/p**2+g*(2*e*p1/p-e1)/p+(d1*p1/p+d*(p2/p-3*(p1/p)**2/2))/2
    zero(U/p - (s-g**2*pi)/p - (d*p1**2/4-g**2*J)/p**3
         - deriv(d*p1/(2*p**2)-g*e/p**2), "residue derivative")
    # Use A²=(E²-JΔ)/P² after checking the numerator polynomial.
    a,b,delta,L,j0 = sp.symbols("A B delta L j")
    zero((a*b+delta*d)**2 - a**2*(b**2-d*j0/L)
         - d*(a**2*j0/L+2*delta*a*b+delta**2*d), "J")
    action = i*t*p+L1+i*p*u
    radial = -t**2*p**2+d*lam+2*i*g*t*e+g**2*((e**2-d*J)/p**2-pi*d)+s*d
    xi = sp.Symbol("xi")
    C, Y = -xi*p/d, xi/p
    # Substitute u_theta = i xi u_r from (6).
    rhs = Y*(lam+U)-(2*t*C-2*i*g*C*e/p**2)*u-C*u**2
    zero((d*deriv(action)+action**2-radial).subs(v, rhs/(i*xi)), "Riccati sign")
    T,V = sp.symbols("T V")
    root = 1+T*x/2+(V/2-T**2/8)*x**2
    zp = sp.diff(x*root, x)
    for r in range(3):
        zero(sp.expand(zp**2-(1+2*T*x+(3*V+T**2/4)*x**2)).coeff(x,r), "Z' square")
        inv = 1-3*T*x/2+(15*T**2/8-3*V/2)*x**2
        zero(sp.expand(inv*root**3-1).coeff(x,r), "inverse cube")
    print("PASS exact Riccati equation, horizon cancellation, mean residue and Taylor coefficients")


if __name__ == "__main__":
    check_identities()
