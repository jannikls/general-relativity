"""Quasi-static (slow-manifold) continuation of the matched branch for r>6 with explicit quadratic roots of N(q)=0.
N(r,h,p,q) is exactly quadratic in q: N = c2 q^2 + c1 q + c0 with c2 = -g D / T > 0 for r>6."""
import sys
import mpmath as mp
import dszlib as D
mp.mp.dps = 30
H6 = mp.mpf('17.261703015132538971194092529'); P6 = mp.mpf('9.60802278541940196763543305641')
def quad(r, h, p):
    v = [D.Nfun(r, h, p, mp.mpf(x)) for x in (-1, 0, 1)]
    c2 = (v[2] + v[0]) / 2 - v[1]; c1 = (v[2] - v[0]) / 2; c0 = v[1]
    return c2, c1, c0
def qplus(r, h, p):
    c2, c1, c0 = quad(r, h, p)
    disc = c1 * c1 - 4 * c2 * c0
    if disc < 0:
        return None, disc, c2
    return (-c1 + mp.sqrt(disc)) / (2 * c2), disc, c2
g = D.six_germ(H6, P6, N=250)
x0 = mp.mpf(2)
h, p, q = g.state(x0, 2)
r = 6 + x0
print("germ q(8) =", mp.nstr(q, 15), " q+ root =", mp.nstr(qplus(r, h, p)[0], 15))
dr = mp.mpf('0.0025')
def F(rr, hh, pp):
    qq, disc, c2 = qplus(rr, hh, pp)
    if qq is None: raise ValueError(("fold", rr, disc))
    return pp, qq
n = 0
try:
    while r < 30:
        k1 = F(r, h, p); k2 = F(r + dr/2, h + dr/2*k1[0], p + dr/2*k1[1])
        k3 = F(r + dr/2, h + dr/2*k2[0], p + dr/2*k2[1]); k4 = F(r + dr, h + dr*k3[0], p + dr*k3[1])
        h += dr/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); p += dr/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); r += dr; n += 1
        if n % 200 == 0 or (r > 16.5 and n % 20 == 0):
            qq, disc, c2 = qplus(r, h, p)
            Q = D.quantities(r, h, p, qq)
            print("r=%8s h=%12s p=%10s q+=%10s sqrt(disc)/(2c2)=%11s T=%9s S=%10s N_q/k=%9s phi/r^2=%8s" % (mp.nstr(r,6), mp.nstr(h,9), mp.nstr(p,8),
                  mp.nstr(qq,7), mp.nstr(mp.sqrt(disc)/(2*c2),5), mp.nstr(Q['T'],6), mp.nstr(Q['S'],5), mp.nstr(D.N_q(r,h,p,qq)/Q['k'],5), mp.nstr(h/mp.pi**2/r**2,6)), flush=True)
except ValueError as e:
    print("FOLD: discriminant of N(q)=0 becomes negative at r ~", mp.nstr(e.args[0][1], 10), " disc =", mp.nstr(e.args[0][2], 5))
    print("last state h,p =", mp.nstr(h, 15), mp.nstr(p, 15))
