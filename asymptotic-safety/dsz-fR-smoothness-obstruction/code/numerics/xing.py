"""Independent verification of the matched 'analytic crossing' at r_c = 2.6061525614...
Stages selected by argv[1]: 'germ' | 'seams' | 'newton' | 'six'
"""
import sys, json, time
import mpmath as mp
import dszlib as D

mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 60
ARCH = dict(
    phi0=mp.mpf('0.025753332809406681180605786'),
    phi1=mp.mpf('-0.032909195260820463239110542'),
    R=mp.mpf('2.6061525614263624078650229302023042733505635'),
    P=mp.mpf('0.3281835761342976827928022554624137679036326'),
)
a = D.A_SING_mp()
SEAM1 = mp.mpf(5) / 4
SEAM2 = mp.mpf(64) / 25
NG = 70          # germ orders
XA = mp.mpf(1) / 64   # offset from 18/13 for germ evaluation
XC = mp.mpf(1) / 256  # offset from r_c for germ evaluation
R0 = mp.mpf('0.01')


def radius(ser, last=10):
    n = len(ser.a) - 1
    return min(abs(ser.a[j]) ** (-mp.mpf(1) / j) for j in range(n - last, n + 1) if ser.a[j] != 0)


def origin_to(h0, p0, r_target):
    g = D.origin_germ(h0, p0, N=80)
    y = g.state(R0, 2)
    y, _, _ = D.integrate(R0, y, r_target)
    return y


def a_germ_from(ha, pa, side, r_target, qguess):
    g = D.a_germ(ha, pa, qguess, N=NG)
    y = g.state(side * XA, 2)
    y, _, _ = D.integrate(a + side * XA, y, r_target)
    return y, g


def rc_to(R, P, r_target):
    g = D.movable_germ(R, P, N=NG)
    side = 1 if r_target > R else -1
    y = g.state(side * XC, 2)
    y, _, _ = D.integrate(R + side * XC, y, r_target)
    return y, g


def residuals(v, qguess):
    h0, p0, ha, pa, R, P = v
    yo = origin_to(h0, p0, SEAM1)
    yal, _ = a_germ_from(ha, pa, -1, SEAM1, qguess)
    yar, _ = a_germ_from(ha, pa, +1, SEAM2, qguess)
    yc, _ = rc_to(R, P, SEAM2)
    return [yo[i] - yal[i] for i in range(3)] + [yar[i] - yc[i] for i in range(3)]


def arch_vector():
    h0 = mp.pi ** 2 * ARCH['phi0']; p0 = mp.pi ** 2 * ARCH['phi1']
    # (ha, pa) from the r_c side: integrate r_c germ back to a + XA and fit a-germ there
    yc, _ = rc_to(ARCH['R'], ARCH['P'], a + XA)
    return h0, p0, yc


def fit_a(y_target, side, ha, pa, qguess):
    """find (ha,pa) s.t. a-germ at a+side*XA matches (h,p) of y_target; return ha,pa,q-mismatch"""
    for it in range(12):
        def F(hh, pp):
            g = D.a_germ(hh, pp, qguess, N=NG)
            s = g.state(side * XA, 2)
            return [s[0] - y_target[0], s[1] - y_target[1]], s[2] - y_target[2]
        f0, dq = F(ha, pa)
        eps = mp.mpf(10) ** (-(mp.mp.dps // 2))
        f1, _ = F(ha + eps, pa); f2, _ = F(ha, pa + eps)
        J = mp.matrix([[(f1[0] - f0[0]) / eps, (f2[0] - f0[0]) / eps], [(f1[1] - f0[1]) / eps, (f2[1] - f0[1]) / eps]])
        d = mp.lu_solve(J, mp.matrix(f0))
        ha -= d[0]; pa -= d[1]
        if max(abs(d[0]), abs(d[1])) < mp.mpf(10) ** (-(mp.mp.dps - 8)):
            break
    f0, dq = F(ha, pa)
    return ha, pa, dq, f0


if __name__ == '__main__':
    stage = sys.argv[1]
    t0 = time.time()
    R, P = ARCH['R'], ARCH['P']
    if stage == 'germ':
        g = D.movable_germ(R, P, N=NG)
        print("beta*(r_c) =", mp.nstr(D.beta_star(R), 25), "  germ radius est ~", mp.nstr(radius(g), 6))
        hc, pc, qc = g.a[0], g.a[1], 2 * g.a[2]
        Q = D.quantities(R, hc, pc, qc)
        print("at r_c: h,p,q =", mp.nstr(hc, 20), mp.nstr(pc, 20), mp.nstr(qc, 20), " T,S =", mp.nstr(Q['T'], 3), mp.nstr(Q['S'], 3),
              " U =", mp.nstr(Q['U'], 15))
        z0 = 6 * g.a[3]
        # residues of the two trace fractions
        v0 = (7 * pc + (6 + R) * qc) / 2
        c = D.coeffs_at(R)
        S1 = 2 * pc + c['cS'] * qc - mp.mpf(5) / 2 * pc + c['D'] * z0 + (mp.mpf(9) / 2) * (R - 2) * qc
        V0 = c['l'] * pc + c['m'] * qc - c['k'] * z0
        print("Res(U/T) =", mp.nstr(Q['U'] / v0, 25), " Res(V/S) =", mp.nstr(V0 / S1, 25), " sum =", mp.nstr(Q['U'] / v0 + V0 / S1, 5))
        for dl in ['1e-6', '1e-12', '-1e-12', '-1e-6']:
            s = mp.mpf(dl)
            h, p, q, z = g.state(s, 3)
            Q = D.quantities(R + s, h, p, q)
            V = Q['W1'] - Q['k'] * z
            print(f"  r_c{dl:>7}: U/T={mp.nstr(Q['U']/Q['T'],12):>18} V/S={mp.nstr(V/Q['S'],12):>18} sum-L={mp.nstr(Q['U']/Q['T']+V/Q['S']-Q['L'],5)} T={mp.nstr(Q['T'],5)} S={mp.nstr(Q['S'],5)}")
        # ODE residual of germ at r_c +- XC
        for s in (XC, -XC):
            h, p, q, z = g.state(s, 3); Q = D.quantities(R + s, h, p, q)
            E = Q['k'] * Q['T'] * z - Q['T'] * Q['W1'] + (Q['L'] * Q['T'] - Q['U']) * Q['S']
            print("  cleared residual at r_c%+.4f :" % float(s), mp.nstr(E, 5))
    elif stage == 'seams':
        h0, p0, yc = arch_vector()
        qg = -0.5
        ha, pa, dq, f0 = fit_a(yc, +1, mp.mpf('-0.15'), mp.mpf('-0.33'), qg)
        print("fit a-germ from r_c side: ha =", mp.nstr(ha, 40), " pa =", mp.nstr(pa, 40))
        print("   right-side q mismatch (right amplitude proxy) =", mp.nstr(dq, 5), " h,p mismatch", [mp.nstr(x, 3) for x in f0])
        res = residuals([h0, p0, ha, pa, R, P], qg)
        print("seam residuals with archive data:", [mp.nstr(x, 5) for x in res])
        print("phi(a), phi'(a) =", mp.nstr(ha / mp.pi ** 2, 20), mp.nstr(pa / mp.pi ** 2, 20))
        print("secs", round(time.time() - t0, 1))
    elif stage == 'newton':
        # independent re-solve from a start rounded to 9 significant digits
        h0, p0, yc = arch_vector()
        ha, pa, dq, f0 = fit_a(yc, +1, mp.mpf('-0.15'), mp.mpf('-0.33'), -0.5)
        exact = [h0, p0, ha, pa, R, P]
        v = [mp.mpf(mp.nstr(x, 9)) for x in exact]
        for it in range(8):
            F0 = residuals(v, -0.5)
            nrm = max(abs(x) for x in F0)
            print("iter", it, "|F| =", mp.nstr(nrm, 5), " r_c =", mp.nstr(v[4], 45), flush=True)
            if nrm < mp.mpf(10) ** (-(mp.mp.dps - 12)):
                break
            J = mp.matrix(6, 6)
            for j in range(6):
                eps = mp.mpf(10) ** (-(mp.mp.dps // 2)) * max(1, abs(v[j]))
                w = list(v); w[j] += eps
                Fj = residuals(w, -0.5)
                for i in range(6):
                    J[i, j] = (Fj[i] - F0[i]) / eps
            d = mp.lu_solve(J, mp.matrix(F0))
            v = [v[i] - d[i] for i in range(6)]
        names = ['h0', 'p0', 'ha', 'pa', 'r_c', 'p_c']
        for n_, x, e in zip(names, v, exact):
            print(f"{n_:>4} = {mp.nstr(x, 45)}   |diff to archive| = {mp.nstr(abs(x - e), 3)}")
        print("phi0 =", mp.nstr(v[0] / mp.pi ** 2, 30), " phi1 =", mp.nstr(v[1] / mp.pi ** 2, 30))
        sv = mp.svd_r(J, compute_uv=False)
        print("Jacobian singular values:", [mp.nstr(s, 4) for s in sv])
        print("secs", round(time.time() - t0, 1))
    elif stage == 'six':
        xm = mp.mpf(sys.argv[3]) if len(sys.argv) > 3 else mp.mpf(1) / 8
        g = D.movable_germ(R, P, N=NG)
        y = g.state(XC, 2)
        mins = dict(T=mp.inf, S=mp.inf)
        cnt = [0]
        def mon(rr, st):
            Q = D.quantities(rr, *st); mins['T'] = min(mins['T'], Q['T']); mins['S'] = min(mins['S'], Q['S']); cnt[0] += 1
            return False
        y, steps, ser = D.integrate(R + XC, y, 6 - xm, monitor=mon)
        print("reached 6 - %s in %d steps; min T = %s, min S = %s (on (r_c+XC, 6-xm])" % (mp.nstr(xm, 5), steps, mp.nstr(mins['T'], 6), mp.nstr(mins['S'], 6)))
        print("state at 6-xm:", [mp.nstr(x, 25) for x in y])
        lam_here = D.F_q(6 - xm, *y)
        print("F_q along trajectory at 6-xm:", mp.nstr(lam_here, 10))
        # fit six-germ (h6,p6) to (h,p) at 6-xm; q mismatch is the x^lambda6 remnant (should be ~0)
        h6, p6 = y[0] + xm * y[1], y[1] + xm * y[2]
        for it in range(15):
            def Fs(hh, pp):
                gg = D.six_germ(hh, pp, N=NG)
                s = gg.state(-xm, 2)
                return [s[0] - y[0], s[1] - y[1]], s[2] - y[2], gg
            f0, dq, gg = Fs(h6, p6)
            eps = mp.mpf(10) ** (-(mp.mp.dps // 2))
            f1, _, _ = Fs(h6 + eps, p6); f2, _, _ = Fs(h6, p6 + eps)
            J = mp.matrix([[(f1[0] - f0[0]) / eps, (f2[0] - f0[0]) / eps], [(f1[1] - f0[1]) / eps, (f2[1] - f0[1]) / eps]])
            d = mp.lu_solve(J, mp.matrix(f0))
            h6 -= d[0]; p6 -= d[1]
            if max(abs(d[0]), abs(d[1])) < mp.mpf(10) ** (-(mp.mp.dps - 10)):
                break
        f0, dq, gg = Fs(h6, p6)
        print("h6 =", mp.nstr(h6, 30), " p6 =", mp.nstr(p6, 30), " q6 =", mp.nstr(2 * gg.a[2], 30))
        print("phi(6) =", mp.nstr(h6 / mp.pi ** 2, 20), " phi'(6) =", mp.nstr(p6 / mp.pi ** 2, 20))
        print("q mismatch at 6-xm (germ vs incoming):", mp.nstr(dq, 5), "  6-germ radius est ~", mp.nstr(radius(gg), 6))
        lam6 = D.F_q(mp.mpf(6), h6, p6, 2 * gg.a[2])
        print("lambda_6 =", mp.nstr(lam6, 20))
        Q6 = D.quantities(mp.mpf(6), h6, p6, 2 * gg.a[2])
        print("T(6), S(6) =", mp.nstr(Q6['T'], 12), mp.nstr(Q6['S'], 12))
        # DSZ e3 printed vs true along the incoming solution at 6 - eps
        print("DSZ e3 test along the incoming solution (true residue vs printed (5.3)):")
        for e in ['1e-2', '1e-3', '1e-4', '1e-6', '1e-8']:
            ee = mp.mpf(e)
            hh, pp, qq = gg.state(-ee, 2)
            ph, ph1, ph2 = hh / mp.pi ** 2, pp / mp.pi ** 2, qq / mp.pi ** 2
            base = (mp.mpf(73) / 10 * ph * ph1 - mp.mpf(18) / 5 * ph * ph2 - mp.mpf(207) / 5 * ph1 ** 2 + mp.mpf(594) / 5 * ph1 * ph2) / (2 * ph1 + ph)
            e3pr = base - 512 * mp.pi ** 2 / 15 * (ph - 3 * ph1) * (18 * ph2 - 6 * ph1 + ph)
            e3tr = base - 256 * mp.pi ** 2 / 15 * (ph - 3 * ph1) * (18 * ph2 - 6 * ph1 + ph)
            print("   eps=%s  e3_true=%s  e3_printed=%s  F(6,state)/pi^2=%s" % (e, mp.nstr(e3tr, 8), mp.nstr(e3pr, 8), mp.nstr(D.F_fun(mp.mpf(6), hh, pp, qq) / mp.pi ** 2, 8)))
        print("secs", round(time.time() - t0, 1))
