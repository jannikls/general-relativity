"""Singular amplitude A at r = 18/13 for given origin data (phi0, phi0').
Usage: amp.py dps phi0 phi1 [depth_k]  -> prints JSON."""
import sys, json, time
import mpmath as mp
import dszlib as D


def approach_a(h0, p0, depths, N=40, r_start=mp.mpf('0.01'), Ngerm=80, verbose=False):
    g = D.origin_germ(h0, p0, N=Ngerm)
    lam0 = None
    h, p, q = g.state(r_start, 2)
    a = D.A_SING_mp()
    out = []
    r = r_start
    y = (h, p, q)
    minT = mp.inf; maxS = -mp.inf; minS = mp.inf
    Tmax = -mp.inf
    def mon(rr, st):
        nonlocal Tmax, maxS, minS
        Q = D.quantities(rr, *st)
        Tmax = max(Tmax, Q['T']); maxS = max(maxS, Q['S']); minS = min(minS, Q['S'])
        return False
    for xk in depths:
        rt = a - xk
        y, steps, ser = D.integrate(r, y, rt, N=N, monitor=mon)
        r = rt
        hh, pp, qq, zz, ww = ser.state(0, 4)
        lam = D.B_q(r, hh, pp, qq)
        out.append(dict(x=xk, h=hh, p=pp, q=qq, z=zz, w=ww, lam=lam, steps=steps))
    return out, g, dict(Tmax=Tmax, Smax=maxS, Smin=minS)


def amplitude(rows):
    lam = rows[-1]['lam']
    nu = 2 - lam
    raw = [(r['x'], r['x'] ** nu * r['w']) for r in rows]
    # A_raw = A - b x^nu + O(x): two-point eliminations on consecutive depths
    ests = []
    for (x1, A1), (x2, A2) in zip(raw[:-1], raw[1:]):
        b = (A1 - A2) / (x2 ** nu - x1 ** nu)
        ests.append(A2 + b * x2 ** nu)
    return lam, raw, ests


if __name__ == '__main__':
    dps = int(sys.argv[1]); mp.mp.dps = dps
    phi0 = mp.mpf(sys.argv[2]); phi1 = mp.mpf(sys.argv[3])
    kmax = int(sys.argv[4]) if len(sys.argv) > 4 else 16
    h0 = mp.pi ** 2 * phi0; p0 = mp.pi ** 2 * phi1
    t0 = time.time()
    depths = [mp.mpf(10) ** (-k) for k in range(2, kmax + 1)]
    rows, g, ex = approach_a(h0, p0, depths)
    lam, raw, ests = amplitude(rows)
    last = rows[-1]
    x = last['x']
    hstar = last['h'] + last['p'] * x + last['q'] * x ** 2 / 2 + last['z'] * x ** 3 / 6
    pstar = last['p'] + last['q'] * x + last['z'] * x ** 2 / 2
    qstar = last['q'] + last['z'] * x
    lam0 = D.N_q(mp.mpf(0), h0, p0, g.a[2] * 2) * 768 / (108)
    res = dict(phi0=str(phi0), phi1=str(phi1), dps=dps, q0=mp.nstr(2 * g.a[2], 25), lam0=mp.nstr(lam0, 25),
               h_a=mp.nstr(hstar, 25), p_a=mp.nstr(pstar, 25), q_a=mp.nstr(qstar, 25),
               b0=mp.nstr(hstar / mp.pi ** 2, 12), b1=mp.nstr(pstar / mp.pi ** 2, 12),
               lam_star=mp.nstr(lam, 25), A_ests=[mp.nstr(e, 22) for e in ests[-4:]],
               A_raw_last=mp.nstr(raw[-1][1], 22), Tmax=mp.nstr(ex['Tmax'], 8), Smin=mp.nstr(ex['Smin'], 8),
               Smax=mp.nstr(ex['Smax'], 8), steps=sum(r['steps'] for r in rows), secs=round(time.time() - t0, 1))
    print(json.dumps(res))
