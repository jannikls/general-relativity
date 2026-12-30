"""What happens to the matched crossing branch for r > 6?
stage 'germ'   : analytic germ at r=6 (from h6,p6 of the incoming branch), radius / singularity direction,
                 profile on (6, 6+0.9R): T, S, N_q, stiffness N_q/k, phi/r^2.
stage 'family' : forward integration of germ + delta*q-perturbation from r = 6 + x0 (one-parameter right family).
stage 'outer'  : quasi-static outer solution h'' = Q0(r,h,p) with N(r,h,p,Q0)=0 from 6+x0 to 50.
stage 'reverse': reverse shooting from r=Rbig back to 6+x0, Newton on (h,p)(Rbig) to match the germ there.
"""
import sys, time
import mpmath as mp
import dszlib as D

stage = sys.argv[1]
mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 60
H6 = mp.mpf('17.261703015132538971194092529')
P6 = mp.mpf('9.60802278541940196763543305641')


def prof(r, h, p, q, z=None):
    Q = D.quantities(r, h, p, q)
    Nq = D.N_q(r, h, p, q)
    return Q['T'], Q['S'], Nq, (Nq / Q['k'] if Q['k'] != 0 else mp.inf)


if stage == 'germ':
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    t = time.time()
    g = D.six_germ(H6, P6, N=N)
    a = g.a
    print("N =", N, " secs", round(time.time() - t, 1))
    for j in (50, 100, 150, 200, 250, N):
        if j < len(a):
            print("  j=%4d |a_j|^(-1/j)=%s  a_j/a_{j-1}=%s" % (j, mp.nstr(abs(a[j]) ** (-mp.mpf(1) / j), 8), mp.nstr(a[j] / a[j - 1], 8)))
    # Domb-Sykes: a_j/a_{j-1} ~ (1/R0)(1 - (1+g)/j)  -> extrapolate 1/R0 linearly in 1/j
    js = list(range(N - 40, N + 1))
    rat = [a[j] / a[j - 1] for j in js]
    sg = [1 if x > 0 else -1 for x in rat]
    print("  sign pattern of last ratios:", ''.join('+' if s > 0 else '-' for s in sg))
    j1, j2 = N - 20, N
    r1, r2 = a[j1] / a[j1 - 1], a[j2] / a[j2 - 1]
    inv = (r2 * j2 - r1 * j1) / (j2 - j1)
    print("  Domb-Sykes 1/R0 =", mp.nstr(inv, 10), " -> singularity at r = 6 +", mp.nstr(1 / inv, 10))
    R = 1 / abs(inv)
    print("profile of the analytic germ for r>6 (T, S, N_q, N_q/k = forward instability rate, phi/r^2):")
    for x in [mp.mpf(x) for x in ['0.001', '0.01', '0.1', '0.25', '0.5', '1', '1.5', '2', '2.5', '3', '3.5', '3.8', '4.0']]:
        if x > 0.97 * R:
            break
        h, p, q, z = g.state(x, 3)
        T, S, Nq, rate = prof(6 + x, h, p, q)
        print("  r=%7s h=%14s p=%12s q=%12s T=%11s S=%11s N_q=%11s N_q/k=%11s phi/r^2=%9s" % (
            mp.nstr(6 + x, 5), mp.nstr(h, 8), mp.nstr(p, 8), mp.nstr(q, 8), mp.nstr(T, 6), mp.nstr(S, 6), mp.nstr(Nq, 6), mp.nstr(rate, 6),
            mp.nstr(h / mp.pi ** 2 / (6 + x) ** 2, 6)))
    print("same on the left (r<6), germ vs incoming branch region:")
    for x in [mp.mpf(x) for x in ['0.5', '1', '2', '3']]:
        if x > 0.97 * R:
            break
        h, p, q, z = g.state(-x, 3)
        T, S, Nq, rate = prof(6 - x, h, p, q)
        print("  r=%7s h=%14s p=%12s q=%12s T=%11s S=%11s N_q/k=%11s" % (mp.nstr(6 - x, 5), mp.nstr(h, 8), mp.nstr(p, 8), mp.nstr(q, 8), mp.nstr(T, 6), mp.nstr(S, 6), mp.nstr(rate, 6)))

elif stage == 'family':
    x0 = mp.mpf(sys.argv[3]); rend = mp.mpf(sys.argv[4])
    g = D.six_germ(H6, P6, N=250)
    h, p, q = g.state(x0, 2)
    for k in [None, 10, 30, 50]:
        for sgn in ([1] if k is None else [1, -1]):
            dq = 0 if k is None else sgn * mp.mpf(10) ** (-k)
            y = (h, p, q + dq)
            hist = []
            def mon(rr, st):
                T, S, Nq, rate = prof(rr, *st)
                hist.append((rr, T, S, st[2]))
                return T <= 0 or S <= 0 or abs(st[2]) > 1e8
            try:
                yy, steps, ser = D.integrate(6 + x0, y, rend, N=40, monitor=mon, maxsteps=20000)
                rr, T, S, qq = hist[-1] if hist else (6 + x0, 0, 0, 0)
                print("dq=%-8s end r=%s steps=%d T=%s S=%s q=%s" % ('0' if k is None else ('+' if sgn > 0 else '-') + '1e-%d' % k,
                      mp.nstr(rr, 10), steps, mp.nstr(T, 5), mp.nstr(S, 5), mp.nstr(qq, 8)), flush=True)
            except Exception as ex:
                rr = hist[-1][0] if hist else None
                print("dq=%s stopped at r=%s (%s)" % (k, mp.nstr(rr, 8) if rr else None, str(ex)[:60]), flush=True)

elif stage in ('outer', 'reverse'):
    x0 = mp.mpf(sys.argv[3]); Rbig = mp.mpf(sys.argv[4])
    g = D.six_germ(H6, P6, N=250)
    hx, px, qx = g.state(x0, 2)

    def Q0(r, h, p, qguess):
        f = lambda qq: D.Nfun(r, h, p, qq)
        return mp.findroot(f, qguess)

    if stage == 'outer':
        # RK4 on the reduced 2nd-order system, q from N=0 (root continued from the germ)
        r = 6 + x0; h, p = hx, px; qg = qx
        dr = mp.mpf('0.01') if Rbig <= 60 else mp.mpf('0.05')
        out_at = set([mp.mpf(x) for x in ['8.5','10','12','13','14','15','16','17','18','19','20','22','25','30','40','50','100','200','500']])
        print("  germ q at 6+x0 =", mp.nstr(qx, 12), "  N-root q there =", mp.nstr(Q0(r, h, p, qx), 12))
        def F(rr, hh, pp):
            global qg
            qq = Q0(rr, hh, pp, qg); qg = qq
            return pp, qq
        n = 0
        while r < Rbig - dr / 2:
            k1 = F(r, h, p); k2 = F(r + dr / 2, h + dr / 2 * k1[0], p + dr / 2 * k1[1])
            k3 = F(r + dr / 2, h + dr / 2 * k2[0], p + dr / 2 * k2[1]); k4 = F(r + dr, h + dr * k3[0], p + dr * k3[1])
            h += dr / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p += dr / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            r += dr; n += 1
            if n % 100 == 0 or any(abs(r - o) < dr / 2 for o in out_at):
                qq = Q0(r, h, p, qg)
                T, S, Nq, rate = prof(r, h, p, qq)
                if any(abs(r - o) < dr / 2 for o in out_at):
                    print("  r=%6s h=%14s p=%12s q=%10s T=%10s S=%10s N_q/k=%10s phi/r^2=%9s" % (mp.nstr(r, 4), mp.nstr(h, 9), mp.nstr(p, 9),
                          mp.nstr(qq, 7), mp.nstr(T, 6), mp.nstr(S, 6), mp.nstr(rate, 6), mp.nstr(h / mp.pi ** 2 / r ** 2, 6)), flush=True)
                if T <= 0 or S <= 0:
                    print("  trace zero reached near r =", mp.nstr(r, 8)); break
    else:
        hR = mp.mpf(sys.argv[5]); pR = mp.mpf(sys.argv[6])
        def shoot(hh, pp):
            qq = Q0(Rbig, hh, pp, mp.mpf(sys.argv[7]) if len(sys.argv) > 7 else 2 * hh / Rbig ** 2)
            mins = [mp.inf]
            def mon(rr, st):
                T, S, Nq, rate = prof(rr, *st); mins[0] = min(mins[0], T, S)
                return T <= 0 or S <= 0
            y, steps, ser = D.integrate(Rbig, (hh, pp, qq), 6 + x0, N=40, monitor=mon, maxsteps=40000)
            return y, steps, mins[0]
        for it in range(10):
            y, steps, mn = shoot(hR, pR)
            f0 = [y[0] - hx, y[1] - px]
            print("iter", it, "hR,pR =", mp.nstr(hR, 15), mp.nstr(pR, 15), " mismatch(h,p) =", mp.nstr(f0[0], 5), mp.nstr(f0[1], 5),
                  " q-mismatch =", mp.nstr(y[2] - qx, 5), " min(T,S) on path =", mp.nstr(mn, 5), " steps", steps, flush=True)
            if max(abs(f0[0]), abs(f0[1])) < mp.mpf(10) ** (-(mp.mp.dps - 15)):
                break
            e = mp.mpf(10) ** (-(mp.mp.dps // 2)) * max(1, abs(hR))
            y1, _, _ = shoot(hR + e, pR); y2, _, _ = shoot(hR, pR + e)
            J = mp.matrix([[(y1[0] - y[0]) / e, (y2[0] - y[0]) / e], [(y1[1] - y[1]) / e, (y2[1] - y[1]) / e]])
            d = mp.lu_solve(J, mp.matrix(f0))
            hR -= d[0]; pR -= d[1]
        print("phi(Rbig) =", mp.nstr(hR / mp.pi ** 2, 15), " phi'(Rbig) =", mp.nstr(pR / mp.pi ** 2, 15), " phi/r^2 =", mp.nstr(hR / mp.pi ** 2 / Rbig ** 2, 10))

if stage == 'bisect':
    # knife-edge (separatrix) continuation: fix (h,p) at r0, bisect on q between 'q blows up' and 'S hits 0'
    r0 = mp.mpf(sys.argv[3]); h0_, p0_ = mp.mpf(sys.argv[4]), mp.mpf(sys.argv[5]); qlo, qhi = mp.mpf(sys.argv[6]), mp.mpf(sys.argv[7])
    rend = mp.mpf(sys.argv[8]); nb = int(sys.argv[9])
    def fate(qq):
        last = [r0, None]
        def mon(rr, st):
            Q = D.quantities(rr, *st); last[0] = rr; last[1] = (Q['T'], Q['S'], st)
            return Q['S'] <= 0 or Q['T'] <= 0 or abs(st[2]) > 1e6
        try:
            y, steps, ser = D.integrate(r0, (h0_, p0_, qq), rend, N=36, monitor=mon, maxsteps=60000)
        except Exception as ex:
            return 'err', last
        if last[1] is None:
            return 'end', last
        T, S, st = last[1]
        if S <= 0 or T <= 0: return 'down', last
        if abs(st[2]) > 1e6: return 'up', last
        return 'end', last
    flo, _ = fate(qlo); fhi, _ = fate(qhi)
    print("fates at bracket:", flo, fhi, flush=True)
    best = None
    for i in range(nb):
        qm = (qlo + qhi) / 2
        f, last = fate(qm)
        if f == flo: qlo = qm
        else: qhi = qm
        if f == 'end':
            best = (qm, last); print("reached rend at bisection step", i); break
        if i % 10 == 0 or i == nb - 1:
            print("step %3d q=%s fate=%s reached r=%s" % (i, mp.nstr(qm, 40), f, mp.nstr(last[0], 10)), flush=True)
    # profile along the best (midpoint) trajectory
    qm = (qlo + qhi) / 2
    rows = []
    def rec(rr, ser):
        rows.append((rr, ser.a[0], ser.a[1], 2 * ser.a[2]))
    def mon2(rr, st):
        Q = D.quantities(rr, *st)
        return Q['S'] <= 0 or Q['T'] <= 0 or abs(st[2]) > 1e6
    y, steps, ser = D.integrate(r0, (h0_, p0_, qm), rend, N=36, record=rec, monitor=mon2, maxsteps=60000)
    print("separatrix q(r0) =", mp.nstr(qm, 45), " last r =", mp.nstr(rows[-1][0], 10))
    marks = [mp.mpf(x) for x in ['14', '16', '18', '20', '25', '30', '35', '40', '45', '50']]
    for mk in marks:
        cand = [rw for rw in rows if rw[0] <= mk]
        if not cand or cand[-1][0] < mk - 1: continue
        rr, hh, pp, qq = cand[-1]
        Q = D.quantities(rr, hh, pp, qq); Nq = D.N_q(rr, hh, pp, qq)
        print("  r=%7s h=%13s p=%11s q=%10s T=%10s S=%10s N_q/k=%9s phi/r^2=%9s L/h=%9s" % (mp.nstr(rr, 5), mp.nstr(hh, 8), mp.nstr(pp, 8), mp.nstr(qq, 7),
              mp.nstr(Q['T'], 6), mp.nstr(Q['S'], 6), mp.nstr(Nq / Q['k'], 5), mp.nstr(hh / mp.pi ** 2 / rr ** 2, 7), mp.nstr(Q['L'] / hh, 5)))
