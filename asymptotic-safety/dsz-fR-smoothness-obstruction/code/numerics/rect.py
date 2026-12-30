"""A over the Table-2 rounding rectangle: 9x9 grid incl. corners/edges, plus deep centre."""
import sys, json, time
from multiprocessing import Pool
import mpmath as mp


def job(args):
    dps, s0, s1, kmax = args
    import dszlib as D, amp
    mp.mp.dps = dps
    phi0 = mp.mpf('0.0299') + mp.mpf(s0) * mp.mpf('0.00005')
    phi1 = mp.mpf('-0.0364') + mp.mpf(s1) * mp.mpf('0.00005')
    h0 = mp.pi ** 2 * phi0; p0 = mp.pi ** 2 * phi1
    depths = [mp.mpf(10) ** (-k) for k in range(2, kmax + 1)]
    t = time.time()
    rows, g, ex = amp.approach_a(h0, p0, depths)
    lam, raw, ests = amp.amplitude(rows)
    lam0 = D.N_q(mp.mpf(0), h0, p0, g.a[2] * 2) * 768 / 108
    return dict(s0=s0, s1=s1, phi0=mp.nstr(phi0, 8), phi1=mp.nstr(phi1, 8), A=mp.nstr(ests[-1], 15),
                Aprev=mp.nstr(ests[-2], 15), lam=mp.nstr(lam, 10), lam0=mp.nstr(lam0, 10),
                Tmax=mp.nstr(ex['Tmax'], 6), Smax=mp.nstr(ex['Smax'], 6), secs=round(time.time() - t, 1))


if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'grid':
        grid = [(-1 + i / 4, -1 + j / 4) for i in range(9) for j in range(9)]
        tasks = [(40, a, b, 14) for a, b in grid]
        with Pool(2) as P:
            res = P.map(job, tasks)
        for r in res:
            print(json.dumps(r))
        As = [float(r['A']) for r in res]
        print("MIN_A", min(As), "MAX_A", max(As), "max|A-Aprev|", max(abs(float(r['A']) - float(r['Aprev'])) for r in res),
              "maxTmax", max(float(r['Tmax']) for r in res), "maxSmax", max(float(r['Smax']) for r in res))
    else:
        mp.mp.dps = int(sys.argv[2]); kmax = int(sys.argv[3])
        import amp, dszlib as D
        h0 = mp.pi ** 2 * mp.mpf('0.0299'); p0 = mp.pi ** 2 * mp.mpf('-0.0364')
        depths = [mp.mpf(10) ** (-k) for k in range(2, kmax + 1)]
        rows, g, ex = amp.approach_a(h0, p0, depths, N=int(sys.argv[4]) if len(sys.argv) > 4 else 40)
        lam, raw, ests = amp.amplitude(rows)
        print("lam* =", mp.nstr(lam, 30))
        for k, e in enumerate(ests):
            print("depth", k + 3, "A_est", mp.nstr(e, 28))
        last = rows[-1]; x = last['x']
        print("h(a) =", mp.nstr(last['h'] + last['p'] * x + last['q'] * x ** 2 / 2, 30))
        print("p(a) =", mp.nstr(last['p'] + last['q'] * x + last['z'] * x ** 2 / 2, 30))
        print("q(a) =", mp.nstr(last['q'] + last['z'] * x, 30), " z(a) ~", mp.nstr(last['z'], 20))
