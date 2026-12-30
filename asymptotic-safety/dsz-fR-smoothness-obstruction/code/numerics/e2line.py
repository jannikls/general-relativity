"""Finite-offset 'regular line' of DSZ (5.11): zeros in g0 of e2(r2-eps2; g0,g1) at fixed g1, several eps2.
Also e2(a-eps)/eps along given shots.  Bounded integrations (abort if a trace -> 0)."""
import sys
import mpmath as mp
import dszlib as D
mp.mp.dps = 24
a = D.A_SING_mp()
E2S = [mp.mpf(x) for x in ['1e-1', '3e-2', '1e-2', '3e-3', '1e-3', '3e-4', '1e-4', '1e-5', '1e-6']]
def states(g0, g1):
    h0 = mp.pi**2*g0; p0 = mp.pi**2*g1
    g = D.origin_germ(h0, p0, N=60)
    y = g.state(mp.mpf('0.01'), 2); r = mp.mpf('0.01'); out = {}
    bad = [False]
    def mon(rr, st):
        Q = D.quantities(rr, *st)
        if abs(Q['T']) < 1e-3 or abs(Q['S']) < 1e-4: bad[0] = True; return True
        return False
    for e in E2S:
        try:
            y, steps, _ = D.integrate(r, y, a - e, N=30, monitor=mon, maxsteps=4000); r = a - e
        except RuntimeError:
            return None
        if bad[0]: return None
        out[e] = D.B_fun(a, *y) / mp.pi**2
    return out
mode = sys.argv[1]
if mode == 'shot':
    for g0, g1 in [('0.0299', '-0.0364'), ('0.027202784498766485942', '-0.0364')]:
        st = states(mp.mpf(g0), mp.mpf(g1))
        print("shot", g0, g1, " e2(a-eps)/eps:", ' '.join('%s:%s' % (mp.nstr(e, 2), mp.nstr(st[e]/e, 6)) for e in E2S), flush=True)
else:
    g1 = mp.mpf(sys.argv[2]); lo, hi, n = mp.mpf(sys.argv[3]), mp.mpf(sys.argv[4]), int(sys.argv[5])
    grid = [lo + (hi - lo)*i/(n - 1) for i in range(n)]
    vals = []
    for g0 in grid:
        v = states(g0, g1); vals.append(v)
        print("g0=%s %s" % (mp.nstr(g0, 6), 'unreached' if v is None else ' '.join(mp.nstr(v[e], 4) for e in E2S)), flush=True)
    for e in E2S:
        roots = []
        for i in range(n - 1):
            if vals[i] is None or vals[i+1] is None: continue
            f0, f1 = vals[i][e], vals[i+1][e]
            if f0 * f1 < 0:
                roots.append(grid[i] + (grid[i+1] - grid[i]) * f0 / (f0 - f1))
        print("ROOTS g1=%s eps2=%s : g0 = %s" % (mp.nstr(g1, 5), mp.nstr(e, 2), [mp.nstr(x, 6) for x in roots]), flush=True)
