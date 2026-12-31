"""Legendre discretization with numerical exterior impedance."""
import settings
import numpy as np
from numpy.polynomial import legendre as npleg
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.linalg import eigvalsh

K0 = 1331.0/1536.0

def chi(s):
    out = np.zeros_like(s)
    m = s < 1
    out[m] = np.exp(-1.0/(1.0 - s[m]))
    return out

def bstep(t):
    t = np.asarray(t, float)
    out = np.zeros_like(t)
    out[t >= 1] = 1.0
    m = (t > 0) & (t < 1)
    tt = t[m]
    ex = np.clip(1.0/tt - 1.0/(1.0 - tt), -700, 700)
    out[m] = 1.0/(1.0 + np.exp(ex))
    return out

def cold_profile(R):
    m0 = K0*(1 - 1/R)**2
    u0 = m0/R
    d0 = 2*K0*(1 - 1/R)/R**2
    return u0, d0

_chi_int = None
def chi_integral():
    global _chi_int
    if _chi_int is None:
        x, wq = npleg.leggauss(400)
        s = 0.5*(x + 1)
        _chi_int = 0.5*np.sum(wq*chi(s))
    return _chi_int

def amplitude(R):
    R = np.asarray(R, float)
    out = np.zeros_like(R)
    m = (R > 1.03) & (R < 5.0)
    Rm = R[m]
    u0, d0 = cold_profile(Rm)
    I = 2*np.pi*chi_integral()
    out[m] = d0*(1 - 3*u0)*np.sqrt(d0 + u0*(1 - 6*u0))/(I*(1 - 2*u0)**2) * bstep((Rm - 1.03)/0.06)*bstep((5.0 - Rm)/0.08)
    return out

def gauss_rule_minus_chiprime(n):
    """Gauss rule on [0,1] for the weight -chi'(s) = chi/(1-s)^2 (discretised Stieltjes + Golub-Welsch)."""
    x, wq = npleg.leggauss(2000)
    s = 0.5*(x + 1); w = 0.5*wq*chi(s)/(1 - s)**2
    keep = w > 1e-300
    s = s[keep]; w = w[keep]
    # Lanczos on diag(s) with start vector sqrt(w)
    q = np.sqrt(w); beta0 = np.linalg.norm(q); q = q/beta0
    Q = [q]; al = []; be = []
    qprev = np.zeros_like(q); b = 0.0
    for kk in range(n):
        v = s*Q[-1] - b*qprev
        a = np.dot(Q[-1], v); v = v - a*Q[-1]
        for qq in Q:                      # full reorthogonalisation
            v -= np.dot(qq, v)*qq
        al.append(a)
        b = np.linalg.norm(v); be.append(b)
        qprev = Q[-1]; Q.append(v/b)
    Jm = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
    ev, evec = np.linalg.eigh(Jm)
    wts = beta0**2*evec[0, :]**2
    return ev, wts


class Star:
    def __init__(self, sigma, h=0.0025, r_lo=0.80, r_hi=5.45, tol=1e-13, verbose=False, cold_metric=False, band=0.45):
        self.sigma = sigma; self.band = band
        self.r = np.arange(r_lo, r_hi + 0.5*h, h)
        r = self.r
        # kernel tables in D
        s2 = sigma**2
        Dg = np.linspace(0.0, 1.0, 4001)
        x, wq = npleg.leggauss(240)
        tau = 0.5*(x + 1)
        K1 = np.zeros_like(Dg); K2 = np.zeros_like(Dg)
        for i, D in enumerate(Dg[:-1]):
            tmax = np.sqrt(np.expm1(2*s2*(1 - D)))
            t = tmax*tau
            sv = D + np.log1p(t*t)/(2*s2)
            c = chi(sv)
            K1[i] = 2*tmax*0.5*np.sum(wq*np.sqrt(1 + t*t)*c)/s2
            K2[i] = 2*tmax*0.5*np.sum(wq*t*t/np.sqrt(1 + t*t)*c)/s2
        self.K1 = CubicSpline(Dg, K1); self.K2 = CubicSpline(Dg, K2)
        # cold start
        w = np.zeros_like(r)
        ins = (r > 1) & (r < 5)
        u0, d0 = cold_profile(r[ins]); w[ins] = u0/(1 - 2*u0)
        M5 = K0*16/25
        w[r >= 5] = M5/(r[r >= 5] - 2*M5)
        A = amplitude(r)
        occ = np.where(A > 0)[0]
        self.iters = 0
        for it in range(400):
            mu, m, d, Pi, wnew = self._update(w, A, occ)
            if cold_metric:
                break
            err = np.max(np.abs(wnew - w))
            w = 0.5*w + 0.5*wnew
            self.iters = it + 1
            if verbose and it % 10 == 0:
                print('   static iter %d  max|dw| = %.3e  M = %.12f' % (it, err, m[-1]))
            if err < tol:
                break
        mu, m, d, Pi, wnew = self._update(w, A, occ)
        self.resid = np.max(np.abs(wnew - w))
        self.w = w; self.mu = mu; self.m = m; self.d = d; self.Pi = Pi; self.A = A
        self.M = m[-1]
        self.mu_s = CubicSpline(r, mu); self.w_s = CubicSpline(r, w); self.m_s = CubicSpline(r, m)
        ell = r*r*w/(1 - w)
        self.ell_s = CubicSpline(r, ell)
        self.Vc_s = CubicSpline(r, mu - 0.5*np.log(1 - w))
        self.matter_lo = r[np.where(d > 1e-14)[0][0]]; self.matter_hi = r[np.where(d > 1e-14)[0][-1]]

    def _update(self, w, A, occ):
        r = self.r; h = r[1] - r[0]; s2 = self.sigma**2
        ws = CubicSpline(r, w/r)
        mu = ws.antiderivative()(r)
        ell = r*r*w/(1 - w)
        Vc_raw = mu - 0.5*np.log(1 - w)                 # additive constant in mu cancels in D
        d = np.zeros_like(r); Pi = np.zeros_like(r)
        Rj = r[occ]; Aj = A[occ]; ellj = ell[occ]; Vcj = Vc_raw[occ]
        band = int(self.band/h)
        for i in range(len(r)):
            lo = np.searchsorted(Rj, r[i] - band*h); hi = np.searchsorted(Rj, r[i] + band*h)
            if hi <= lo:
                continue
            fac = 1 + ellj[lo:hi]/r[i]**2
            D = (mu[i] + 0.5*np.log(fac) - Vcj[lo:hi])/s2
            msk = (D < 1) & (D > -1e-9)
            if not msk.any():
                continue
            Dm = np.clip(D[msk], 0, 1)
            wt = h*Aj[lo:hi][msk]/Rj[lo:hi][msk]*fac[msk]
            d[i] = np.sum(wt*self.K1(Dm)); Pi[i] = np.sum(wt*self.K2(Dm))
        m = CubicSpline(r, d).antiderivative()(r)
        wnew = (m + r*Pi)/(r - 2*m)
        mu = mu - mu[-1] + 0.5*np.log(1 - 2*m[-1]/r[-1])
        return mu, m, d, Pi, wnew

    # background functions
    def alpha(self, r): return np.exp(self.mu_s(r))
    def kk(self, r): return np.sqrt(1 - 2*self.m_s(r)/r)


def cumint_cos(g):
    """g sampled at midpoints xi_i=(i+1/2)pi/n of an even 2pi-periodic function; returns int_0^{xi_i} g and int_0^pi g."""
    n = len(g)
    xi = (np.arange(n) + 0.5)*np.pi/n
    kvec = np.arange(n)
    Cm = np.cos(np.outer(kvec, xi))                # (k,i)
    c = (2.0/n)*Cm.dot(g); c[0] *= 0.5
    out = c[0]*xi + (np.sin(np.outer(xi, kvec[1:]))/kvec[1:]).dot(c[1:])
    return out, c[0]*np.pi


class Response:
    """orbit sums for a given star; fields in a Legendre basis on [r1,r2]."""
    def __init__(self, star, nb=120, dR=0.01, ns=8, J=7, nxi=96, r1=None, r2=None, verbose=False):
        self.star = st = star
        sig = st.sigma
        self.r1 = r1 if r1 is not None else st.matter_lo - 0.03
        self.r2 = r2 if r2 is not None else st.matter_hi + 0.03
        self.nb = nb; self.J = J
        sn, sw = gauss_rule_minus_chiprime(ns)
        Rc = np.arange(1.03 + 0.5*dR, 5.0, dR)
        Ac = amplitude(Rc)
        keep = Ac > 1e-22
        Rc = Rc[keep]; Ac = Ac[keep]
        ell = st.ell_s(Rc); ellp = st.ell_s(Rc, 1)
        # d/dR [A/(R ell')] by spline on a fine grid
        Rf = np.linspace(1.03, 5.0, 8001)[1:-1]
        gf = amplitude(Rf)/(Rf*st.ell_s(Rf, 1))
        dgs = CubicSpline(Rf, gf).derivative()
        dG = dgs(Rc)
        Vc = st.Vc_s(Rc)
        xi = (np.arange(nxi) + 0.5)*np.pi/nxi
        cosx = np.cos(xi); sinx = np.sin(xi)
        js = np.arange(-J, J + 1)
        nj = len(js)
        norb = len(Rc)*ns
        G = np.zeros((norb, nj, nb)); Hh = np.zeros((norb, nj, nb))
        nu = np.zeros((norb, nj)); WE = np.zeros(norb); WL = np.zeros(norb)
        self.orb = []
        o = 0
        s2 = sig**2
        for ic, R in enumerate(Rc):
            L2 = ell[ic]; L = np.sqrt(L2)
            Phi0 = lambda rr, lnH: st.mu_s(rr) + 0.5*np.log(1 + L2/rr**2) - lnH
            curv = st.w_s(R, 1)/R + 2*st.w_s(R)*(1 - st.w_s(R))/R**2      # (ln H)_rr at the minimum
            for im in range(ns):
                s = sn[im]
                lnH = Vc[ic] + s2*s; H = np.exp(lnH)
                amp = np.sqrt(2*s2*s/max(curv, 1e-6))
                # turning points
                a = R; b = R + 0.5*amp
                while Phi0(b, lnH) < 0: b += 0.5*amp
                ra = brentq(Phi0, a, b, args=(lnH,), xtol=1e-15, rtol=1e-15)
                b = R - 0.5*amp
                while Phi0(b, lnH) < 0: b -= 0.5*amp
                rp = brentq(Phi0, b, R, args=(lnH,), xtol=1e-15, rtol=1e-15)
                rm = 0.5*(ra + rp); dr = 0.5*(ra - rp)
                rr = rm + dr*cosx
                mu = st.mu_s(rr); al = np.exp(mu); kq = st.kk(rr)
                p2 = (1 + L2/rr**2)*np.expm1(-2*(mu + 0.5*np.log(1 + L2/rr**2) - lnH))
                p2 = np.maximum(p2, 1e-300)
                e = H/al
                beta = np.sqrt(p2)/e
                gt = dr*sinx/(kq*al*beta)                   # dt/dxi
                Om = al*al*L/(H*rr*rr)
                t, Th = cumint_cos(gt)
                psi, PsiH = cumint_cos(gt*Om)
                omr = np.pi/Th; Omb = PsiH/Th
                th = omr*t; pst = psi - Omb*t
                # basis at orbit nodes
                xm = (2*rr - (self.r1 + self.r2))/(self.r2 - self.r1)
                Bv = npleg.legvander(xm, nb - 1)            # (nxi, nb)
                ph = pst[None, :] - js[:, None]*th[None, :]   # (nj, nxi)
                wG = (omr/nxi)*gt
                wH = -(omr/nxi)*(dr*sinx/kq)
                G[o] = (np.cos(ph)*wG[None, :]).dot(Bv)
                Hh[o] = (np.sin(ph)*wH[None, :]).dot(Bv)
                nu[o] = Omb + js*omr
                WE[o] = L2*Ac[ic]*sw[im]*dR/(4*s2*R*omr)
                WL[o] = -sw[im]*dR*(L**3*H/omr)*((1 - s)**2*dG[ic]/2 + Ac[ic]/(4*s2*R*(R*R + L2)))
                self.orb.append((R, s, rp, ra, omr, Omb))
                o += 1
        self.G = G.reshape(norb*nj, nb); self.H = Hh.reshape(norb*nj, nb)
        self.nu = nu.reshape(-1)
        self.WE = np.repeat(WE, nj); self.WL = np.repeat(WL, nj)
        self.norb = norb
        self._field_setup()

    def _field_setup(self):
        st = self.star; nb = self.nb
        xq, wq = npleg.leggauss(3*nb + 40)
        half = 0.5*(self.r2 - self.r1)
        rq = 0.5*(self.r1 + self.r2) + half*xq
        wr = half*wq
        B = npleg.legvander(xq, nb - 1)
        dB = np.zeros_like(B)
        for n in range(nb):
            cvec = np.zeros(nb); cvec[n] = 1
            dB[:, n] = npleg.legval(xq, npleg.legder(cvec))/half
        al = st.alpha(rq); kq = st.kk(rq)
        self.S_dd = (dB*(wr*rq**4*kq/al)[:, None]).T.dot(dB)          # int r^4 k/alpha phi_a' phi_b'
        self.S_00a = (B*(wr*4*rq**2/(al*kq))[:, None]).T.dot(B)        # int 4 r^2/(alpha k) phi phi
        self.S_d0 = (dB*(wr*rq**4/al)[:, None]).T.dot(B)               # [a,b] = int r^4/alpha phi_a' phi_b
        self.S_x0 = (B*(wr*4*al*rq**2/kq)[:, None]).T.dot(B)           # int 4 alpha r^2/k phi phi
        self.S_x2 = (B*(wr*rq**4/(al*kq))[:, None]).T.dot(B)           # int r^4/(alpha k) phi phi
        self.b1 = npleg.legvander(np.array([-1.0]), nb - 1)[0]; self.b2 = npleg.legvander(np.array([1.0]), nb - 1)[0]

    def robin(self, lam):
        """C/q_t for the regular flat-core column at r1 and the decaying Schwarzschild column at r2."""
        st = self.star
        a1 = float(st.alpha(self.r1)); r1 = self.r1
        p1 = (lam*r1/a1)**2
        c = 1.0; Cs = 0.0; qs = 0.0
        for n in range(40):
            if n > 0: c = c*p1/(2*n*(2*n + 5))
            Cs += c; qs += c*(2*n + 4)
        rho1 = (Cs*r1**4)/(a1*qs*r1/4)            # C = r^4 sum c_n r^2n ; q_t = (alpha/4) sum (2n+4) c_n r^(2n+1)
        rho2 = exterior_ratio(lam, st.M, self.r2)
        return rho1, rho2

    def pencil(self, lam, coupling=1.0, fL_scale=1.0, qx_scale=1.0):
        nb = self.nb
        den = lam*lam + self.nu**2
        WL = self.WL*fL_scale
        cc = (self.nu*self.WE + WL)/den
        GtD = self.G.T*(cc*self.nu)
        Jtt = GtD.dot(self.G)
        Jtx = qx_scale*(self.G.T*(-cc*lam)).dot(self.H)
        Qxx = qx_scale*(self.H.T*((self.nu*WL - lam*lam*self.WE)/den)).dot(self.H)
        rho1, rho2 = self.robin(lam)
        g = 16*np.pi*coupling
        Mtt = -self.S_dd - self.S_00a + rho2*np.outer(self.b2, self.b2) - rho1*np.outer(self.b1, self.b1) - g*Jtt
        Mtx = lam*self.S_d0 - g*Jtx
        Mxx = self.S_x0 + lam*lam*self.S_x2 - g*Qxx
        Kmat = np.block([[Mtt, Mtx], [Mtx.T, -Mxx]])
        return 0.5*(Kmat + Kmat.T)

    def inertia(self, lam, coupling=1.0):
        ev = eigvalsh(self.pencil(lam, coupling))
        return int(np.sum(ev < 0)), ev

    def smallest(self, lam, coupling=1.0):
        ev = eigvalsh(self.pencil(lam, coupling))
        i = np.argmin(np.abs(ev))
        return ev[i]


def exterior_ratio(lam, M, r_end, r0=None, nser=None):
    """C/q_t at r_end for the solution of the vacuum (Regge-Wheeler) problem decaying at infinity; real or complex lam.
    v = e^{lam z} Psi, r^2 (r-2M) v'' + (2 M r - 2 lam r^3) v' - 6 (r-M) v = 0,  Psi = C/r,  q_t = f C_r/(4 r^2)."""
    from flint import acb, arb, acb_series, ctx
    old = (ctx.prec, ctx.cap)
    ctx.prec = 260; order = 46; ctx.cap = order + 2
    try:
        lamc = acb(lam.real, lam.imag) if isinstance(lam, complex) else acb(lam)
        Mq = acb(M)
        ab = abs(lam)
        if r0 is None:
            r0 = max(60.0/ab, 400.0)                  # optimal truncation ~ e^{-2|lam| r0}
        nser = int(min(2*ab*r0, 150))
        a_prev = acb(0); a = acb(1); r0a = acb(r0)
        v = acb(0); vr = acb(0); rp = acb(1)
        for n in range(nser):
            term = a*rp
            v += term; vr += -n*term/r0a
            a_next = ((6 - n*(n + 1))*a + 2*Mq*(n*n - 4)*a_prev)/(2*lamc*(n + 1))
            a_prev, a = a, a_next
            rp = rp/r0a
        y = [v, vr]
        r = arb(r0); rend = arb(r_end)
        while True:
            rf = float(r.mid())
            if rf - r_end < 1e-13*r_end:
                break
            hl = (rf - 2.0*M)/4.0
            if hl >= (rf - r_end)*(1 - 1e-9):
                hstep = r - rend; rn = rend
            else:
                hstep = arb(hl); rn = r - hstep
            rs = acb_series([acb(r), acb(-hstep)])
            den = rs*rs*(rs - acb_series([2*Mq]))
            M21 = acb_series([acb(-hstep)*6])*(rs - acb_series([Mq]))/den
            M22 = acb_series([acb(hstep)])*(acb_series([2*Mq])*rs - acb_series([2*lamc])*rs*rs*rs)/den
            c21 = [M21[n] for n in range(order)]; c22 = [M22[n] for n in range(order)]
            y0s = [y[0]]; y1s = [y[1]]
            mh = acb(-hstep)
            for n in range(order - 1):
                y0s.append(mh*y1s[n]/(n + 1))
                sacc = acb(0)
                for q in range(n + 1):
                    sacc += c21[q]*y0s[n - q] + c22[q]*y1s[n - q]
                y1s.append(sacc/(n + 1))
            y = [sum(y0s, acb(0)), sum(y1s, acb(0))]
            r = rn
        v5, v_r_surface = y
        re = acb(r_end)
        f = 1 - 2*Mq/re
        Psi = v5; Psir = v_r_surface - lamc*v5/f
        C = re*Psi; Cr = Psi + re*Psir
        qt = f*Cr/(4*re*re)
        ratio = C/qt
        if isinstance(lam, complex):
            return complex(float(ratio.real.mid()), float(ratio.imag.mid()))
        return float(ratio.real.mid())
    finally:
        ctx.prec, ctx.cap = old
