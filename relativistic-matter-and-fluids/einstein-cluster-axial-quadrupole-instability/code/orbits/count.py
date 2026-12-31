import settings, time, warm, numpy as np
from scipy.linalg import lu_factor
st2=warm.Star(0.01,h=.00125)
rs = warm.Response(st2, nb=90, dR=0.01, ns=6, J=5, nxi=64)
x0, x1, y0 = 4e-4, 6e-3, 0.012
def path():
    pts = [complex(x1, y) for y in np.linspace(0, y0, 49)[:-1]]
    pts += [complex(x, y0) for x in np.linspace(x1, x0, 141)[:-1]]
    pts += [complex(x0, y) for y in np.linspace(y0, 0, 801)]
    return pts
def logdet(lam):
    K = rs.pencil(lam)
    assert np.isfinite(K).all()
    lu,piv=lu_factor(K)
    u=lu.diagonal()
    assert np.isfinite(u).all() and (abs(u)>0).all()
    sgn=(-1)**int(np.sum(piv!=np.arange(len(u))))*np.prod(u/abs(u))
    la=np.log(abs(u)).sum()
    return np.angle(sgn), la
t0 = time.time()
pts = path()
ph = []; la = []
for i, z in enumerate(pts):
    zz = z if z.imag != 0 else complex(z.real, 0.0)
    a, l = logdet(zz)
    ph.append(a); la.append(l)
    if i % 100 == 0:
        print('  %d/%d  %.0fs' % (i, len(pts), time.time() - t0), flush=True)
ph = np.array(ph)
d = np.diff(ph); d = (d + np.pi) % (2*np.pi) - np.pi
print('max |phase increment| = %.3f rad ; half-contour phase change = %.6f rad = %.6f pi' % (np.max(np.abs(d)), d.sum(), d.sum()/np.pi))
np.savetxt('contour.csv',np.c_[np.real(pts),np.imag(pts),ph,la],delimiter=',',header='real,imag,principal_phase,log_abs')
assert abs(d.sum()/np.pi-5)<1e-6 and np.max(np.abs(d))<.2
print('sampled index in rectangle [%.1e,%.1e] x [-%.3f,%.3f] = %.4f' % (x0, x1, y0, y0, d.sum()/np.pi))
print('endpoint det signs (real axis): at x1 phase %.3f, at x0 phase %.3f' % (ph[0], ph[-1]))
print('time %.0fs' % (time.time() - t0))
