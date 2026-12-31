# Read-only: reproduce quoted gains from archived CSVs; Richardson-extrapolate the time-domain rates in N.
import numpy as np
from scipy.optimize import brentq
base = "evidence/"
def load(f):
    d = np.loadtxt(f); return d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4]
rows = {}
for tag in ('packet/warm20', 'packet/warm32', 'packet/warm48', 'packet/warm64', 'packet/free20', 'packet/free32', 'packet/free48'):
    t, cu, sh, pr, pt = load(base + tag + '.csv')
    m = (t >= 1600) & (t <= 8000)
    slope = np.polyfit(t[m], np.log(cu[m]), 1)[0]
    late = (t >= 6400) & (t <= 8000)
    sl = np.polyfit(t[late], np.log(cu[late]), 1)[0]
    gain = np.log(cu[m][-1]/cu[m][0]); gsh = np.log(sh[m][-1]/sh[m][0])
    sc = int(np.sum(np.diff(np.sign(pr[m])) != 0)); sp = int(np.sum(np.diff(np.sign(pt[m])) != 0))
    mono = bool(np.all(np.diff(np.abs(pt[m])) > 0))
    print('%-14s samples %d  curl slope %.9f  last-block slope %.9f  curl gain %.4f  shear gain %.4f  sign changes proj/point %d/%d  |point| monotone %s' % (tag, m.sum(), slope, sl, gain, gsh, sc, sp, mono))
    rows[tag] = (slope, sl)
def extrap(Ns, vals):
    (n1, n2, n3), (v1, v2, v3) = Ns, vals
    f = lambda p: (n1**-p - n2**-p)/(n2**-p - n3**-p) - (v2 - v1)/(v3 - v2)
    p = brentq(f, 0.5, 6)
    c = (v3 - v2)/(n2**-p - n3**-p)
    return p, v3 + c*n3**-p
for label, idx in (('full-window fit', 0), ('last 1600-unit block', 1)):
    vals = [rows['packet/warm%d' % n][idx] for n in (32, 48, 64)]
    p, lim = extrap((32, 48, 64), vals)
    print('Canonical traces, %s: observed order p = %.2f, N->infinity rate = %.7f' % (label, p, lim))
