# Component check: cold odd-quadrupole matching problem, UNREDUCED formulation, own code.
# State (q_t, W); at every radius the particle rows are solved numerically (no use of the
# eliminated matrix (7)).  High-order Taylor stepping in python-flint (acb_series),
# shell path deformed into the complex r-plane on the pole-free side (checked by two paths).
#   particle rows:
#     Dg = -L q_t e_D ;  Dzeta = -q_t e_D - H_LL J g + H_xL X
#     (D^2 + A H_xx) X = A H_xL J g + A L[(alpha C/r^4) e_D - Omega q_x e_E]
#     C = W - 8 pi N L X_D ,  q_x = (lam W - 8 pi N L Omega X_E)/(4 alpha r^2)
#   field rows:  dW/dx = 4 r^2 q_t/alpha + 8 pi N (2 g_E + L zeta_E) ,  dq_t/dx = alpha C/r^4 + lam q_x
import sys
from flint import acb, arb, acb_series, ctx, fmpq

import os
PREC = int(os.environ.get('EC_PREC', '400'))
ORDER = int(os.environ.get('EC_ORDER', '84'))
CTRL = os.environ.get('EC_CTRL', '')
ctx.prec = PREC
ctx.cap = ORDER + 2

Kq = fmpq(1331, 1536)
K = arb(1331)/1536
M5 = K*16/25

def cser(c):
    return acb_series([acb(c)])

# --- lapse: closed form primitive of w/s -----------------------------------------------
import mpmath as mp
mp.mp.dps = 130
_K = mp.mpf(1331)/1536
_roots = mp.polyroots([1, -2*_K, 4*_K, -2*_K], maxsteps=2000, extraprec=2000)
_cs = [_K*(rho - 1)**2/(rho*(3*rho**2 - 4*_K*(rho - 1))) for rho in _roots]
def to_acb(z):
    z = mp.mpc(z)
    return acb(arb(mp.nstr(z.real, 125)), arb(mp.nstr(z.imag, 125)))
ROOTS = [to_acb(x) for x in _roots]
CS = [to_acb(x) for x in _cs]
def prim(s):
    s = acb(s)
    return -(s.log())/2 + sum((c*(s - rho).log() for c, rho in zip(CS, ROOTS)), acb(0))
LNA5 = ((1 - 2*M5/5).log())/2
def lnalpha(r):               # analytic continuation from the real shell segment
    return acb(LNA5) - (prim(5) - prim(r))

def background(r0, h):
    """series in tau of background quantities at r = r0 + h*tau (shell side)."""
    rs = acb_series([acb(r0), acb(h)])
    m = cser(K)*(rs - 1)*(rs - 1)/(rs*rs)
    u = m/rs
    d = cser(2*K)*(rs - 1)/(rs*rs*rs)
    den = rs*rs*rs - cser(2*K)*(rs - 1)*(rs - 1)
    w = cser(K)*(rs - 1)*(rs - 1)/den
    v = (rs - 1)*(cser(K)/den).sqrt()          # analytic sqrt(w)
    k = (cser(1) - 2*u).sqrt()
    # ln alpha^2 = 2 ln alpha(r0) + 2 int_0^tau h w/r dtau
    la2 = (cser(2*h)*w/rs).integral() + cser(2*lnalpha(r0))
    al2 = la2.exp()
    al = (la2/2).exp()
    return rs, m, u, d, w, v, k, al, al2

def shell_matrix(r0, h, lam):
    """2x2 matrix series M(tau) with d/dr (q_t, W) = M (q_t, W)."""
    rs, m, u, d, w, v, k, al, al2 = background(r0, h)
    lam = acb(lam)
    one = cser(1)
    e2 = one/(one - w)                 # e^2
    e = e2.sqrt()
    Lang = rs*e*v
    Om = al*v/rs
    A = al/e
    N8 = cser(2)*d/e                   # 8 pi N
    NL8 = cser(2)*d*rs*v               # 8 pi N L
    AHxx = al2/(rs*rs)*(d*(one + 2*w) + w*(one - 6*u))
    HxL = cser(-2)*k*(one - w)*Om/rs
    HLL = (one - w)*Om/Lang if False else (al/(rs*rs*e))*(one - w)   # avoid 0/0 at r=1
    lam_s = cser(lam)
    det = lam_s*lam_s + Om*Om          # det of D = [[lam,-Om],[Om,lam]]
    def Dinv(a, b):                    # D^{-1}(a,b)
        return ((lam_s*a + Om*b)/det, (lam_s*b - Om*a)/det)
    cols = []
    for (qt0, W0) in ((1, 0), (0, 1)):
        qt = cser(qt0); W = cser(W0)
        # g = -L q_t D^{-1} e_D
        gD, gE = Dinv(-Lang*qt, cser(0))
        JgD, JgE = -gE, gD
        # X system: (D^2 + AHxx) X = rhs0 + local feedback
        #   D^2 = [[lam^2-Om^2, -2 lam Om],[2 lam Om, lam^2-Om^2]]
        #   rhs_D = A HxL Jg_D + A L alpha/r^4 (W - NL8 X_D)
        #   rhs_E = A HxL Jg_E - A L Om (lam W - NL8 Om X_E)/(4 alpha r^2)
        cD = A*Lang*al/(rs*rs*rs*rs)
        cE = A*Lang*Om/(cser(4)*al*rs*rs)
        a11 = lam_s*lam_s - Om*Om + AHxx + (cser(-1) if CTRL == 'flip' else cser(1))*cD*NL8
        a12 = cser(-2)*lam_s*Om
        a21 = cser(2)*lam_s*Om
        a22 = lam_s*lam_s - Om*Om + AHxx - cE*NL8*Om
        b1 = A*HxL*JgD + cD*W
        b2 = A*HxL*JgE - cE*lam_s*W
        dt = a11*a22 - a12*a21
        XD = (b1*a22 - a12*b2)/dt
        XE = (a11*b2 - a21*b1)/dt
        C = W - NL8*XD
        qx = (lam_s*W - NL8*Om*XE)/(cser(4)*al*rs*rs)
        # zeta = D^{-1}(-q_t e_D - HLL Jg + HxL X)
        zD, zE = Dinv(-qt - HLL*JgD + HxL*XD, -HLL*JgE + HxL*XE)
        Wx = cser(4)*rs*rs*qt/al + (cser(0) if CTRL == 'nocurrent' else N8)*(cser(2)*gE + Lang*zE)
        qtx = al*C/(rs*rs*rs*rs) + lam_s*qx
        cols.append((qtx/k, Wx/k))
    # M[i][j] = d(component i)/dr for unit input j
    Mser = [[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]]
    return Mser, dt

def taylor_linear_step(Mser, h, y0, order=ORDER):
    """y' = M y in r, r=r0+h*tau; returns y(tau=1)."""
    h = acb(h)
    Mc = [[[Mser[i][j][n] for n in range(order)] for j in range(2)] for i in range(2)]
    ys = [[acb(y0[0])], [acb(y0[1])]]
    for n in range(order - 1):
        for_i = []
        for i in range(2):
            s = acb(0)
            for j in range(2):
                Mij = Mc[i][j]; yj = ys[j]
                for kk in range(n + 1):
                    s += Mij[kk]*yj[n - kk]
            for_i.append(s*h/(n + 1))
        ys[0].append(for_i[0]); ys[1].append(for_i[1])
    out = [sum(ys[0], acb(0)), sum(ys[1], acb(0))]
    tail = max(abs(ys[0][-1]), abs(ys[1][-1]), abs(ys[0][-2]), abs(ys[1][-2]))
    return out, tail

def poles_near(lam):
    """locate the near-real zeros of Delta and g_* (for step control) with mpmath Newton."""
    lam_m = mp.mpc(acb(lam).real.mid().str(120, radius=False), acb(lam).imag.mid().str(120, radius=False))
    def bg(r):
        m = _K*(r - 1)**2/r**2; u = m/r; d = 2*_K*(r - 1)/r**3
        w = _K*(r - 1)**2/(r**3 - 2*_K*(r - 1)**2)
        pr = lambda s: -mp.log(s)/2 + sum(c*mp.log(s - rho) for c, rho in zip(_cs, _roots))
        la = mp.log(1 - 2*(_K*16/25)/5)/2 - (pr(mp.mpf(5)) - pr(r))
        al2 = mp.exp(2*la)
        return u, d, w, al2
    def Delta(r):
        u, d, w, al2 = bg(r)
        p = lam_m**2*r**2/al2
        B = d*(1 + 4*w) - 6*w*u; C0 = d*(1 + 2*w - w*w/2) - 6*w*u
        return (p + B)*(p + C0) + 4*p*w
    def gst(r):
        u, d, w, al2 = bg(r)
        return lam_m**2*r**2/al2 + w
    found = []
    seeds = [1 + 1e-6*(1 - 1j), 1 + 1e-5*(1 - 1j), 1 + 1e-4*(1 - 1j), 1.001 - 1e-4j, 1.005 - 1e-4j, 1.02 - 1e-3j, 1.1 - 1e-3j,
             3.2 + 1e-3j, 3.5 + 1e-3j, 3.62 + 1e-4j, 3.635 + 1e-4j, 3.8 + 1e-3j, 3.95 + 1e-3j, 4.1 - 1e-3j,
             4.5 - 1e-4j, 4.54 - 1e-4j, 4.6 - 1e-3j, 4.9 - 1e-3j]
    for fn in (Delta, gst):
        for s in seeds:
            try:
                z = mp.findroot(fn, mp.mpc(s), tol=1e-40, maxsteps=80)
            except Exception:
                continue
            if 0.9 < z.real < 5.2 and abs(z.imag) < 0.3 and all(abs(z - f) > 1e-25 for f in found):
                found.append(z)
    return found

def shoot_shell(lam, eta=0.1, verbose=False, nodes=None):
    lam = acb(lam)
    # core regular column at r=1 (flat core with lapse alpha(1))
    al1 = lnalpha(1).exp()
    p1 = (lam/al1)**2
    c = acb(1); Csum = acb(0); qsum = acb(0)
    for n in range(0, 60):
        if n > 0:
            c = c*p1/(2*n*(2*n + 5))
        Csum += c
        qsum += c*(2*n + 4)
    y = [al1*qsum/4, Csum]          # (q_t, C=W) at r=1
    I = acb(0, 1)
    if nodes is None:
        nodes = [acb(1), acb(1) + acb(eta)*(1 + I), acb(2.4) + I*eta, acb(2.6) - I*eta,
                 acb(3.85) - I*eta, acb(4.05) + I*eta, acb(5) - acb(eta) + I*eta, acb(5)]
    pl = poles_near(lam)
    pl_acb = [to_acb(z) for z in pl]
    nsteps = 0; worst = 0.0
    for a, b in zip(nodes[:-1], nodes[1:]):
        seg = b - a; seglen = float(abs(seg).mid())
        direction = seg/abs(seg)
        r0 = a                                  # exact acb bookkeeping of the position
        while True:
            rem = float(abs(b - r0).mid())
            if rem < 1e-30:
                break
            dist = min([float(abs(r0 - z).mid()) for z in pl_acb] + [float(abs(r0).mid()), float(abs(r0 - ROOTS[0]).mid()), float(abs(r0 - ROOTS[1]).mid()), float(abs(r0 - ROOTS[2]).mid())])
            hlen = min(dist/5.0, 0.06)
            if hlen < 1e-12:
                raise RuntimeError('path hits a pole at %s' % r0)
            if hlen >= rem*(1 - 1e-9):
                h = b - r0; r_next = b
            else:
                h = direction*acb(arb(hlen)); r_next = r0 + h
            Mser, _ = shell_matrix(r0, h, lam)
            y, tail = taylor_linear_step(Mser, h, y)      # dy/dtau = h*M(tau) y
            nsteps += 1
            sc = max(float(abs(y[0]).mid()), float(abs(y[1]).mid()))
            worst = max(worst, float(tail.mid())/sc)
            r0 = r_next
    if verbose:
        print('   shell steps %d, worst last-term ratio %.2e, poles used: %s' % (nsteps, worst, [mp.nstr(z, 8) for z in pl]))
    return y

def exterior_column(lam, r0=30000, nser=190):
    """decaying exterior column at r=5: returns (q_t, C)."""
    lam = acb(lam); M = acb(M5)
    # v = e^{lam z} Psi = sum a_n r^-n ; 2 lam (n+1) a_{n+1} = [6-n(n+1)] a_n + 2M (n^2-4) a_{n-1}
    a_prev = acb(0); a = acb(1)
    r0a = acb(r0)
    v = acb(0); vr = acb(0)
    rp = acb(1)
    smallest = None
    for n in range(0, nser):
        term = a*rp
        v += term
        vr += -n*term/r0a
        tt = float(abs(term).mid())
        smallest = tt
        a_next = ((6 - n*(n + 1))*a + 2*M*(n*n - 4)*a_prev)/(2*lam*(n + 1))
        a_prev, a = a, a_next
        rp = rp/r0a
    y = [v, vr]
    r = arb(r0)
    nsteps = 0
    while True:
        rf = float(r.mid())
        if rf - 5.0 < 1e-30:
            break
        hl = (rf - 1.2)/5.0
        if hl >= (rf - 5.0)*(1 - 1e-9):
            hstep = r - 5; r_next = arb(5)
        else:
            hstep = arb(hl); r_next = r - hstep
        r0s = acb_series([acb(r), acb(-hstep)])
        den = r0s*r0s*(r0s - cser(2*M))
        M11 = cser(0); M12 = cser(-hstep)
        M21 = cser(-hstep)*cser(6)*(r0s - cser(M))/den
        M22 = cser(hstep)*(cser(2*M)*r0s - cser(2*lam)*r0s*r0s*r0s)/den
        y, tail = taylor_linear_step([[M11, M12], [M21, M22]], 1, y)
        r = r_next; nsteps += 1
    v5, v_r_surface = y
    f5 = 1 - 2*M/5
    # Psi = e^{-lam z} v with z(5)=0 ; Psi_r = (v_r - lam v/f) ; C = r Psi ; q_t = f C_r/(4 r^2)
    Psi = v5; Psir = v_r_surface - lam*v5/f5
    C5 = 5*Psi
    Cr = Psi + 5*Psir
    qt5 = f5*Cr/(4*25)
    return [qt5, C5], smallest, nsteps

def Fmatch(lam, eta=0.1, verbose=False):
    ys = shoot_shell(lam, eta, verbose)
    ye, small, ns = exterior_column(lam)
    if verbose:
        print('   exterior: smallest series term %.2e, %d steps' % (small, ns))
    return ys[0]*ye[1] - ys[1]*ye[0]

if __name__ == '__main__':
    z0 = acb(arb('0.000009944254122562306340324993580753879658'), arb('0.003413962220508347532341074243111876279444'))
    print('alpha(1) =', lnalpha(1).exp().real.str(45), ' alpha(5) =', LNA5.exp().str(30))
    F0 = Fmatch(z0, 0.1, True)
    print('F(z0), eta=0.10 :', F0.str(12))
    F0b = Fmatch(z0, 0.05, True)
    print('F(z0), eta=0.05 :', F0b.str(12))
    dz = acb('1e-20')
    F1 = Fmatch(z0 + dz, 0.1)
    Fp = (F1 - F0)/dz
    print("F'(z0)          :", Fp.str(12))
    print('Newton correction -F/F\' :', (-F0/Fp).str(8))
    Ff = Fmatch(acb('1e-5', '0.0034'), 0.1)
    print('|F| at 1e-5+0.0034i (scale):', abs(Ff).str(8))
