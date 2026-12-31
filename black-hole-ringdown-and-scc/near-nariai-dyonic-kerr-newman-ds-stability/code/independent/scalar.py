"""Cardoso et al., Table I. Neutral scalar modes on RNdS, in Cauchy units.

Run python3 -B independent/scalar.py with python-flint 0.9.0. All the
enclosures use real Arb balls. The benchmark uses no input data files.
"""
import json
import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  GRPROOF_LOCAL_MAX_THREADS="2")

from flint import arb as R, arb_poly, ctx

ctx.prec = 512
ctx.threads = 1
N = 90
rho = R(4)/5


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def bracket(poly, a, b):
    a, b = R(a), R(b)
    sign = 1 if poly(a) < 0 else -1
    require(sign*poly(a) < 0 and sign*poly(b) > 0, "root bracket")
    for _ in range(330):
        m = (a+b)/2
        if sign*poly(m) < 0:
            a = m
        elif sign*poly(m) > 0:
            b = m
        else:
            break
    require(b-a < R(2)**-300, "bracket width")
    return a.union(b)


def D0(r):
    return r*r-2*r-r**4*R("0.02")


def deriv(r):
    return 2*r-2-2*r**3/25


re = bracket(deriv, 1, 2)
Q2 = -D0(re)*(R(249)/250)**2


def D(r):
    return D0(r)+Q2


rm, rp, rc = [bracket(D, *p) for p in (("0.8", 1), (re.upper(), 2), (5, 6))]
km, kp, kc = -deriv(rm)/(2*rm**2), deriv(rp)/(2*rp**2), -deriv(rc)/(2*rc**2)
require(rm < rp and rp < rc and km > 0 and kp > 0 and kc > 0, "horizon ordering")


def step(center, h, omega2, ell, jet, exponent=None):
    """Continue R and R_r from center to center+h along the real axis."""
    r = arb_poly([center, h])
    Dp = D(r)
    k, e = 0, R(0)
    if exponent is not None:
        # Exact identity at either simple horizon. A starts at t^2.
        k, e = 2, exponent
        require(Dp[0].contains(0), "horizon")
        Dp[0] = 0
        coef = [R(1)]
    else:
        coef = [jet[0], h*jet[1]]
    A = Dp**2
    C = h*h*(omega2*r**4-ell*(ell+1)*Dp)
    terms = [(j, A[k+j], C[k+j-2] if k+j >= 2 else R(0)) for j in range(1, 9-k)]
    for n in range(len(coef), N+1):
        tmp = R(0)
        for j, aj, cj in terms:
            if j > n:
                break
            u = n-j+e
            tmp += coef[n-j]*(u*(u-1+R(k+j)/2)*aj+cj)
        den = A[k]*n*(n+2*e-1+k//2)
        require(not den.contains(0), "series resonance")
        coef.append(-tmp/den)

    # Inductive majorant |a_(N+j)| <= M rho^j on every omitted order.
    big = abs(e)
    require(1-(2*big+1)/N > 0 and A[k] > 0, "denominator")
    cost = sum((abs(aj)*(1+(big+8)/N)**2+abs(cj)/N**2)/rho**j
               for j, aj, cj in terms)
    require(cost < A[k]*(1-(2*big+1)/N), "tail majorant")
    M = sum(abs(v) for v in coef[-8:]).upper()
    tail = M*rho/(1-rho)
    y = sum(coef)+R(0, tail.upper())
    z = sum((n+e)*a for n, a in enumerate(coef))
    z += R(0, (tail*(N+big+1/(1-rho))).upper())
    return y, z/h


def indices(ell, gamma):
    nu = km*gamma
    require(1+ell < nu/kp and nu/kp < 2+ell, "event resonance")
    require(ell < nu/kc and nu/kc < 1+ell, "cosmological resonance")
    return nu


def det(ell, gamma):
    nu = indices(ell, gamma)
    omega2 = -nu**2
    match = R(11)/4

    def propagate(rh, kh, sign, h):
        jet = step(rh, h, omega2, ell, None, -nu/(2*kh))
        r = rh+h
        for count in range(2, 101):
            end = r+(r-rh)/10
            if sign*(end-match) > 0:
                require(sign*(match-r) > 0, "matching direction")
                return step(r, match-r, omega2, ell, jet), count
            require(sign*(match-end) > 0, "ambiguous mesh")
            jet = step(r, end-r, omega2, ell, jet)
            r = end
        raise ArithmeticError("too many steps")

    left, n1 = propagate(rp, kp, 1, R("0.018"))
    right, n2 = propagate(rc, kc, -1, -R("0.2"))
    return left[0]*right[1]-right[0]*left[1], n1+n2


def locate(ell, starts):
    # Secant iterates serve only to propose the two rational endpoints.
    a, b = map(R, starts)
    fa = det(ell, a)[0].mid()
    for _ in range(15):
        fb = det(ell, b)[0].mid()
        if abs(fb) < R("1e-27"):
            break
        a, b, fa = b, (b-fb*(b-a)/(fb-fa)).mid(), fb
    places = 20
    scale = 10**places
    m = int((b*scale).floor().unique_fmpz())
    lo, hi = R(m)/scale, R(m+1)/scale
    indices(ell, lo.union(hi))
    flo, n = det(ell, lo)
    fhi, m2 = det(ell, hi)
    require(flo*fhi < 0 and m2 == n, "opposite signs")
    require(abs(flo) > R("1e-21") and abs(fhi) > R("1e-21"), "endpoint margin")

    def decimal(q):
        return f"{q//scale}.{q%scale:0{places}d}"

    return {"ell": ell, "secant_seeds": starts, "gamma_interval": [decimal(m), decimal(m+1)],
            "determinant_signs": [1 if v > 0 else -1 for v in (flo, fhi)], "steps": n}


def main():
    rows = [locate(0, ["0.84", "0.87"]), locate(1, ["1.48", "1.52"])]
    for row, text in zip(rows, ["0.8539013779", "1.5003853731"]):
        lo, hi = map(R, row["gamma_interval"])
        error = abs(lo.union(hi)-R(text))
        require(error < R("5e-11"), "published comparison")
        row["table_gamma"] = text
        row["absolute_error_lt"] = "0.00000000005"
    print(json.dumps({"reference": "arXiv:1711.10502 Table I",
                      "units": "omega / kappa_minus = -i gamma",
                      "Lambda_M2": "0.06", "Q_over_Qmax": "0.996", "spin": 0,
                      "precision_bits": ctx.prec, "series_degree": N, "comparisons": rows},
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
