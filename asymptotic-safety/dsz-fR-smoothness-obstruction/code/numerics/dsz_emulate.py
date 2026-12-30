"""Replay DSZ's double-shooting recipe (Sec. 5.2) with a standard adaptive integrator.
I1: origin germ -> r2 - eps2 ; match phi, phi' to the analytic 18/13 germ (5.12) ; restart at r2+eps2 (5.14)
I2: integrate to 6 - eps3 with SciPy (DOP853 / LSODA / Radau); report trace-sign changes, state at 6-eps3,
    and compare with DSZ Table 2 (c0, c1) = (1.3266, 0.7521)."""
import sys, json
import numpy as np
from scipy.integrate import solve_ivp
import mpmath as mp
import dszlib as D

mp.mp.dps = 30
PI2 = float(mp.pi ** 2)
A = 18.0 / 13.0


def rhs(r, y):
    h, p, q = y
    f = 5 * (r + 3) * (63 + 27 * r - r * r) / 1728
    g = 5 * r * (r + 3) * (6 - r) * (2 * r + 3) / 1728
    l = (21 + r) / 192; m = (756 - 312 * r - 41 * r * r) / 1536
    k = r * (r - 6) * (13 * r - 18) / 768
    T = 3 * h + (3 + r / 2) * p
    S = 2 * h + (3 - 2.5 * r) * p + 2.25 * (r - 2) ** 2 * q
    L = 4 * h - 2 * r * p; U = f * p - g * q
    z = (T * (l * p + m * q) - (L * T - U) * S) / (k * T)
    return [p, q, z]


def TS(r, y):
    h, p, q = y
    return 3 * h + (3 + r / 2) * p, 2 * h + (3 - 2.5 * r) * p + 2.25 * (r - 2) ** 2 * q


def run(g0, g1, eps2, eps3, method, rtol=1e-12,record=False):
    h0 = mp.pi ** 2 * mp.mpf(g0); p0 = mp.pi ** 2 * mp.mpf(g1)
    og = D.origin_germ(h0, p0, N=80)
    y0 = [float(x) for x in og.state(mp.mpf('0.01'), 2)]
    s1 = solve_ivp(rhs, (0.01, A - eps2), y0, method='DOP853', rtol=rtol, atol=1e-14, dense_output=record)
    yL = s1.y[:, -1]
    # DSZ (5.12): match phi, phi' at r2 - eps2 with the analytic germ at 18/13
    ha, pa = mp.mpf(yL[0]) + eps2 * mp.mpf(yL[1]), mp.mpf(yL[1]) + eps2 * mp.mpf(yL[2])
    qg = yL[2]
    for it in range(30):
        def F(hh, pp):
            gg = D.a_germ(hh, pp, qg, N=40)
            s = gg.state(-mp.mpf(eps2), 1)
            return [s[0] - yL[0], s[1] - yL[1]]
        f0 = F(ha, pa); e = mp.mpf('1e-12')
        f1 = F(ha + e, pa); f2 = F(ha, pa + e)
        J = mp.matrix([[(f1[0] - f0[0]) / e, (f2[0] - f0[0]) / e], [(f1[1] - f0[1]) / e, (f2[1] - f0[1]) / e]])
        d = mp.lu_solve(J, mp.matrix(f0)); ha -= d[0]; pa -= d[1]
        if max(abs(d[0]), abs(d[1])) < 1e-22:
            break
    gg = D.a_germ(ha, pa, qg, N=40)
    yR = [float(x) for x in gg.state(mp.mpf(eps2), 2)]
    # I2 with event detection on T and S
    evT = lambda r, y: TS(r, y)[0]
    evS = lambda r, y: TS(r, y)[1]
    s2 = solve_ivp(rhs, (A + eps2, 6 - eps3), yR, method=method, rtol=rtol, atol=1e-14, events=[evT, evS],dense_output=record)
    if record:return s1,s2
    out = dict(g0=g0, g1=g1, eps2=eps2, eps3=eps3, method=method, status=s2.status, msg=s2.message[:60],
               b0=float(ha) / PI2, b1=float(pa) / PI2, rend=float(s2.t[-1]),
               T_zeros=[round(x, 7) for x in s2.t_events[0]], S_zeros=[round(x, 7) for x in s2.t_events[1]],
               nfev=int(s2.nfev))
    if s2.status == 0:
        y6 = s2.y[:, -1]
        out.update(phi6=y6[0] / PI2, dphi6=y6[1] / PI2, ddphi6=y6[2] / PI2,
                   T6=TS(6 - eps3, y6)[0] / PI2, S6=TS(6 - eps3, y6)[1] / PI2,
                   e3_true=float(D.F_fun(mp.mpf(6), *[mp.mpf(v) for v in y6]) / mp.pi ** 2))
    return out


if __name__ == '__main__':
    g0, g1 = sys.argv[1], sys.argv[2]
    for method in ['DOP853', 'LSODA', 'Radau']:
        for eps2 in [1e-3, 1e-5]:
            for eps3 in [1e-3, 1e-6]:
                try:
                    print(json.dumps(run(g0, g1, eps2, eps3, method)), flush=True)
                except Exception as ex:
                    print(json.dumps(dict(method=method, eps2=eps2, eps3=eps3, error=str(ex)[:120])), flush=True)
