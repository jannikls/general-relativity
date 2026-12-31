# Component check (a): brute-force linearised Ricci tensor for an axial l=2 perturbation of a
# GENERAL static spherical background  ds^2 = -alpha(r)^2 dt^2 + dr^2/k(r)^2 + r^2 dOmega^2
# (alpha, k independent functions -> covers warm stars with radial pressure).
# Own conventions; nothing imported from other programs.
import sympy as sp

t, r, th, ph, eps = sp.symbols('t r theta phi epsilon')
al = sp.Function('alpha')(r)
k = sp.Function('k')(r)
h0 = sp.Function('h0')(t, r)
h1 = sp.Function('h1')(t, r)
x = [t, r, th, ph]
Z = sp.sin(th)**2*sp.cos(th)          # axial l=2, m=0 covector harmonic, phi component

g0 = sp.diag(-al**2, 1/k**2, r**2, r**2*sp.sin(th)**2)
h = sp.zeros(4, 4)
h[0, 3] = h[3, 0] = h0*Z
h[1, 3] = h[3, 1] = h1*Z
g = g0 + eps*h
g0inv = g0.inv()
ginv = g0inv - eps*g0inv*h*g0inv      # exact to O(eps)

def trunc(e):
    e = sp.expand(e)
    return e.coeff(eps, 0) + eps*e.coeff(eps, 1)

Gam = [[[0]*4 for _ in range(4)] for _ in range(4)]
for s in range(4):
    for m in range(4):
        for n in range(m, 4):
            v = 0
            for q in range(4):
                if ginv[s, q] != 0:
                    v += ginv[s, q]*(sp.diff(g[q, m], x[n]) + sp.diff(g[q, n], x[m]) - sp.diff(g[m, n], x[q]))/2
            v = trunc(v)
            Gam[s][m][n] = Gam[s][n][m] = v

def ricci(m, n):
    v = 0
    for s in range(4):
        v += sp.diff(Gam[s][m][n], x[s]) - sp.diff(Gam[s][m][s], x[n])
        for q in range(4):
            v += Gam[s][s][q]*Gam[q][m][n] - Gam[s][n][q]*Gam[q][m][s]
    return trunc(v)

R_tp = ricci(0, 3); R_rp = ricci(1, 3); R_thp = ricci(2, 3)
R_pp0 = ricci(3, 3).coeff(eps, 0)
Rphph = sp.simplify(R_pp0/(r**2*sp.sin(th)**2))      # background R^phi_phi
print('background R^phi_phi =', sp.simplify(Rphph))

dR_tp = R_tp.coeff(eps, 1); dR_rp = R_rp.coeff(eps, 1); dR_thp = R_thp.coeff(eps, 1)

# target-independent definitions
qt = h0/r**2
qx = k*h1/r**2                          # proper-distance component
C = (r**4/al)*(k*sp.diff(qt, r) - sp.diff(qx, t))
Et = sp.simplify((dR_tp - Rphph*h0*Z)/Z)
Er = sp.simplify((dR_rp - Rphph*h1*Z)/Z)
claim_t = (-al*k*sp.diff(C, r) + 4*r**2*qt)/(2*r**2)
claim_x = (-sp.diff(C, t)/al + 4*r**2*qx)/(2*r**2)
print('t-phi residual :', sp.simplify(Et - claim_t))
print('x-phi residual :', sp.simplify(k*Er - claim_x))
# theta-phi equation (for completeness): expect proportional to  d_t h0/alpha^2 - k*alpha^-1 d_r(alpha k h1)
ang = sp.simplify(dR_thp/sp.simplify(sp.diff(Z, th) - 2*sp.cos(th)/sp.sin(th)*Z))
print('theta-phi coefficient :', sp.simplify(ang))
guess = (sp.diff(h0, t)/al**2 - (k/al)*sp.diff(al*k*h1, r))/2
print('theta-phi residual vs (h0_t/alpha^2 - (k/alpha)(alpha k h1)_r)/2 :', sp.simplify(ang - guess), ' / ', sp.simplify(ang + guess))

# background Einstein tensor pieces to confirm  R^phi_phi - R/2 = 8 pi p_T  usage is geometric:
Ric0 = sp.zeros(4, 4)
for m in range(4):
    Ric0[m, m] = sp.simplify(ricci(m, m).coeff(eps, 0))
Rs = sp.simplify(sum(g0inv[m, m]*Ric0[m, m] for m in range(4)))
Gtt = sp.simplify(Ric0[0, 0] - g0[0, 0]*Rs/2)
Grr = sp.simplify(Ric0[1, 1] - g0[1, 1]*Rs/2)
m_ = sp.Function('m')(r)
print('G^t_t with k^2=1-2m/r :', sp.simplify((Gtt/g0[0, 0]).subs(k, sp.sqrt(1 - 2*m_/r)).doit()))
print('G^r_r with k^2=1-2m/r :', sp.simplify((Grr/g0[1, 1]).subs(k, sp.sqrt(1 - 2*m_/r)).doit()))
