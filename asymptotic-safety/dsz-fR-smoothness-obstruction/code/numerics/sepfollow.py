"""Follow the up/down separatrix (knife-edge) of the full DSZ ODE for r>17 by bisection with restarts.
fate 'up' = q -> +inf (|q|>1e6), 'down' = S<=0 or T<=0, 'end' = reached rend."""
import sys
import mpmath as mp
import dszlib as D

mp.mp.dps = int(sys.argv[1])
r0 = mp.mpf(sys.argv[2]); h0 = mp.mpf(sys.argv[3]); p0 = mp.mpf(sys.argv[4])
qlo, qhi = mp.mpf(sys.argv[5]), mp.mpf(sys.argv[6]); rend = mp.mpf(sys.argv[7])
NB = int(sys.argv[8]) if len(sys.argv) > 8 else 36


def run(r, y, record=False):
    rows = []
    last = [r, None]
    def mon(rr, st):
        Q = D.quantities(rr, *st); last[0] = rr; last[1] = (Q['T'], Q['S'], st[2])
        if record:
            rows.append((rr, st))
        return Q['S'] <= 0 or Q['T'] <= 0 or abs(st[2]) > 1e6
    try:
        D.integrate(r, y, rend, N=30, monitor=mon, maxsteps=40000)
    except RuntimeError:
        return 'stall', last[0], rows
    if last[1] is None or last[0] >= rend:
        return 'end', last[0], rows
    T, S, q = last[1]
    if S <= 0 or T <= 0:
        return 'down', last[0], rows
    return 'up', last[0], rows


seg = 0
while True:
    flo, rlo, _ = run(r0, (h0, p0, qlo)); fhi, rhi, _ = run(r0, (h0, p0, qhi))
    if flo == fhi:
        print("SEGMENT %d: bracket fates equal (%s) at r0=%s -> separatrix lost" % (seg, flo, mp.nstr(r0, 8)), flush=True)
        break
    for i in range(NB):
        qm = (qlo + qhi) / 2
        f, rr, _ = run(r0, (h0, p0, qm))
        if f == 'end':
            qlo = qhi = qm; break
        if f == flo:
            qlo, rlo = qm, rr
        else:
            qhi, rhi = qm, rr
    qm = (qlo + qhi) / 2
    f, reach, rows = run(r0, (h0, p0, qm), record=True)
    if f == 'end':
        print("SEGMENT %d: midpoint trajectory reached rend=%s" % (seg, mp.nstr(rend, 5)), flush=True)
    rdev = min(rlo, rhi)
    r1 = r0 + (rdev - r0) / 2 if f != 'end' else rend
    # state at r1 from the recorded midpoint trajectory (nearest base point <= r1)
    cand = [rw for rw in rows if rw[0] <= r1]
    rb, yb = cand[-1]
    Q = D.quantities(rb, *yb)
    print("SEGMENT %d: r0=%s q*(r0)=%s fates(%s,%s) reach~%s -> restart at r=%s: h=%s p=%s q=%s T=%s S=%s N_q/k=%s phi/r^2=%s" % (
        seg, mp.nstr(r0, 8), mp.nstr(qm, 20), flo, fhi, mp.nstr(rdev, 8), mp.nstr(rb, 8), mp.nstr(yb[0], 12), mp.nstr(yb[1], 10),
        mp.nstr(yb[2], 10), mp.nstr(Q['T'], 7), mp.nstr(Q['S'], 7), mp.nstr(D.N_q(rb, *yb) / Q['k'], 5), mp.nstr(yb[0] / mp.pi ** 2 / rb ** 2, 8)), flush=True)
    if f == 'end' or rb >= rend - mp.mpf('0.01'):
        break
    if rb <= r0 + mp.mpf('1e-6'):
        print("no progress; stop", flush=True); break
    r0 = rb; h0, p0, q1 = yb
    found = False
    for dlt in [mp.mpf(x) for x in ['1e-6', '1e-5', '1e-4', '1e-3', '1e-2', '1e-1']]:
        a_, _, _ = run(r0, (h0, p0, q1 - dlt)); b_, _, _ = run(r0, (h0, p0, q1 + dlt))
        if a_ != b_:
            qlo, qhi = q1 - dlt, q1 + dlt; found = True; break
    if not found:
        print("SEGMENT %d: no fate change within +-0.1 of q at r=%s -> separatrix ends" % (seg, mp.nstr(r0, 8)), flush=True)
        break
    seg += 1
print("done")
