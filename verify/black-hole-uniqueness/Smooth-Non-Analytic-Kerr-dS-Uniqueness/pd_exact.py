#!/usr/bin/env python3
"""Raw coordinate check of uncharged Plebański–Demiański, exact over Z[i].

Run python3 -B pd_exact.py with python-flint (tested on 0.9.0). Variables
r,p,M,n,e,k,h,b are algebraically free. Work on S L Q P != 0 and choose
orientation by (tau,r,p,psi), initially on Q,P,L > 0. No GR library or
project code. The complex mass sign depends on the convention for P.

At the evaluation point freeze the constant coordinate vectors
   E0=r² d_tau+d_psi, E1=Q d_r, E2=P d_p, E3=-p² d_tau+d_psi.
These commute even away from the point because all their coefficients
are frozen. They diagonalize g at the center only. At nearby coordinates
x=r+T Q u, y=p+T P v, T=S L, expand the pulled-back metric to degree 2
in u,v. Thus each ordinary derivative in the frozen basis costs 1/T.
The normalization H=S/L² is also frozen. The code checks polynomial
numerators after clearing denominators and verifies every exact division.
"""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from functools import lru_cache
from itertools import combinations, product
import flint

flint.ctx.threads = 1
ring = flint.fmpz_mpoly_ctx.get(("r", "p", "M", "n", "e", "k", "h", "b"))
r, p, M, n, e, k, h, b = ring.gens()
zero, one = ring.constant(0), ring.constant(1)
D = range(4)
pairs = list(combinations(D, 2))


def verify(condition, message):
    if not condition:
        raise ArithmeticError(message)


def quotient(num, den):
    out = num // den
    verify(den != 0 and out*den == num, "inexact polynomial division")
    return out


class Jet:
    """Scalar jet with Taylor coefficients in order 1,u,v,u²,uv,v²."""
    def __init__(self, a, x=zero, y=zero, xx=zero, xy=zero, yy=zero):
        self.c = (a, x, y, xx, xy, yy)

    def __add__(self, other):
        other = other if isinstance(other, Jet) else Jet(other)
        return Jet(*(a+b for a, b in zip(self.c, other.c)))

    def __neg__(self):
        return Jet(*(-a for a in self.c))

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(*(a*other for a in self.c))
        a, x, y, xx, xy, yy = self.c
        c, u, v, uu, uv, vv = other.c
        return Jet(a*c, a*u+x*c, a*v+y*c, a*uu+x*u+xx*c,
                   a*uv+x*v+y*u+xy*c, a*vv+y*v+yy*c)

    def __pow__(self, power):
        out = Jet(one)
        if power < 0:
            verify(self.c[0] == one, "nonunit inverse")
            t = self-one
            return (out-t+t*t)**(-power)
        for _ in range(power):
            out = out*self
        return out

    def over(self, poly):
        return Jet(*(quotient(a, poly) for a in self.c))

    def d(self, i):
        return self.c[i] if i in (1, 2) else zero

    def dd(self, i, j):
        if i not in (1, 2) or j not in (1, 2):
            return zero
        return (2 if i == j else 1)*self.c[i+j+1]


def radial(x):
    return x**4*(-h-b*b*k) - x**3*(2*b*n) + x**2*e - x*(2*M) + k


def angular(y):
    return y**4*(-h-b*b*k) + y**3*(2*b*M) - y**2*e + y*(2*n) + k


Q, P = radial(r), angular(p)
S, L = r*r+p*p, 1-b*r*p
T = S*L
x, y = Jet(r, T*Q), Jet(p, zero, T*P)
sj = (x*x+y*y).over(S)
lj = (Jet(one)-x*y*b).over(L)
qj, pj = radial(x).over(Q), angular(y).over(P)
# A=(d_tau+y²d_psi)/S, B=(x²d_psi-d_tau)/S on the frozen vectors.
j0 = Jet(zero)
A = [(y*y+r*r).over(S), j0, j0, (y*y-p*p).over(S)]
B = [(x*x-r*r).over(S), j0, j0, (x*x+p*p).over(S)]
# g/H = [ -q A² + p_poly B² ]/(sj lj²) + normalized radial terms.
g = [[(A[i]*A[j]*qj*(-Q) + B[i]*B[j]*pj*P)*sj**-1*lj**-2
      for j in D] for i in D]
g[1][1] = sj*qj**-1*lj**-2*Q
g[2][2] = sj*pj**-1*lj**-2*P
diag = (-Q, Q, P, P)
for i, j in product(D, repeat=2):
    verify(g[i][j].c[0] == (diag[i] if i == j else 0), "frozen Gram")


@lru_cache(None)
def low(a, i, j):
    """(2T/H) Gamma_aij."""
    return g[a][i].d(j)+g[a][j].d(i)-g[i][j].d(a)


@lru_cache(None)
def high(a, i, j):
    """2T Gamma^a_ij."""
    return quotient(low(a, i, j), diag[a])


@lru_cache(None)
def curvature(i, j, u, v):
    """4T²/H times all-lower R, [nabla_u,nabla_v] acting on vectors."""
    second = g[i][v].dd(j, u)+g[j][u].dd(i, v)-g[i][u].dd(j, v)-g[j][v].dd(i, u)
    return 2*second + sum(low(a, i, v)*high(a, j, u)-low(a, i, u)*high(a, j, v)
                          for a in D)


def epsilon(*indices):
    if len(set(indices)) != 4:
        return zero
    parity = sum(indices[i] > indices[j] for i, j in pairs)
    return (-1)**parity * Q*P


def identity(i, j, u, v):
    """The complex identity tensor divided by H²."""
    sign = int((i, j) == (u, v)) - int((i, j) == (v, u))
    return sign*diag[i]*diag[j], epsilon(i, j, u, v)


# Real and imaginary polynomial components of U/H and z L before
# multiplying z, Y and xi by the common constant c, c^3=M0/(M-i n).
def plane(i, j):
    first = (A[i]*int(j == 1)-A[j]*int(i == 1))*Q
    second = (B[j]*int(i == 2)-B[i]*int(j == 2))*(-P)
    return first*lj**-2, second*lj**-2


def mul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


U = {(i, j): plane(i, j) for i, j in product(D, repeat=2)}
Z = (x*lj**-1, -y*lj**-1)
Y = {ij: mul(Z, val) for ij, val in U.items()}
# S times components of the constant vector d_tau-i b d_psi.
Xi = [(one, -b*p*p), (zero, zero), (zero, zero), (-one, -b*r*r)]


def check_curvature():
    for i, j in product(D, repeat=2):
        ric = sum(quotient(curvature(a, i, a, j), diag[a]) for a in D)
        verify(ric == (12*h*S**3*diag[i] if i == j else 0), f"Ricci {i}{j}")
    # w = -(M-i n) L³/(r-i p)³. The four-index normalization
    # (4 T²/H) H² = 4 S³ cancels its cubic denominator.
    cubic = (r**3-3*r*p*p, 3*r*r*p-p**3)
    w = mul((-M, n), cubic)
    for (i, j), (u, v) in product(pairs, repeat=2):
        ident = identity(i, j, u, v)
        uu = mul(tuple(jet.c[0] for jet in U[i, j]),
                 tuple(jet.c[0] for jet in U[u, v]))
        shape = tuple(3*uu[t]+ident[t] for t in (0, 1))
        expected = 4*(L**3*mul(w, shape)[0] + h*S**3*ident[0])
        verify(curvature(i, j, u, v) == expected, f"Weyl {i}{j}{u}{v}")
    # For P with +2np the opposite sign leaves a nonzero polynomial.
    wrong = mul((-M, -n), cubic)
    residual = curvature(0, 1, 2, 3)-8*L**3*Q*P*wrong[1]
    verify(residual == 16*L**3*Q*P*n*cubic[0] and residual != 0, "NUT sign")
    print("PASS  exact Ric=3hg (16), R=h Re I+Re[w(3UU+I)] (36),"
          " w=-(M-i n)L^3/(r-i p)^3, opposite NUT sign rejected")


def check_current():
    verify(Xi[0][0]*r*r-Xi[3][0]*p*p == S and
           Xi[0][1]*r*r-Xi[3][1]*p*p == 0 and
           Xi[0][0]+Xi[3][0] == 0 and Xi[0][1]+Xi[3][1] == -b*S,
           "coordinate Xi")
    # Hodge star *U=-i U, U.U=-4 in the frozen basis.
    norm = [zero, zero]
    for i, j in pairs:
        u = tuple(a.c[0] for a in U[i, j])
        square = mul(u, u)
        for t in (0, 1):
            norm[t] += 2*quotient(square[t], diag[i]*diag[j])
            star = sum(quotient(epsilon(i, j, a, d)*U[a, d][t].c[0],
                                diag[a]*diag[d]) for a, d in pairs)
            verify(star == (u[1] if t == 0 else -u[0]), "chirality")
    verify(norm == [-4, 0], "U.U")
    for a in D:
        for t in (0, 1):
            interior = sum(mul(Xi[d], tuple(q.c[0] for q in U[d, a]))[t] for d in D)
            verify(Z[t].d(a) == S*interior, f"dz {a} component {t}")
        for i, j in pairs:
            for t in (0, 1):
                # Multiply nabla Y = -I_(xi,.) by 2LT/H.
                actual = 2*Y[i, j][t].d(a)-sum(
                    high(d, a, i)*Y[d, j][t].c[0]+high(d, a, j)*Y[i, d][t].c[0]
                    for d in D)
                expected = -2*S*sum(mul(Xi[d], identity(d, a, i, j))[t] for d in D)
                verify(actual == expected, f"CKY {a}{i}{j} component {t}")
    # Derivative in units H/(2TS) of xi=d_tau-i b d_psi, constant
    # even in the frozen basis. Specializing n=b=0 makes it real.
    def nabla(a, j, t):
        return sum((2*g[j][d].d(a)-low(d, a, j))*Xi[d][t] for d in D)

    for i, j in product(D, repeat=2):
        for t in (0, 1):
            verify(nabla(i, j, t)+nabla(j, i, t) == 0, "Killing")
    # Real part of (1+i*) nabla xi=(M/z²-hz)U determines the entire
    # chiral identity. M0=M here. k and e are still free.
    coeff = (M*(r*r-p*p)-h*S**2*r, 2*M*r*p+h*S**2*p)
    for i, j in pairs:
        actual = nabla(i, j, 0)
        expected = 2*mul(coeff, tuple(a.c[0] for a in U[i, j]))[0]
        verify((actual-expected).subs({"b": 0, "n": 0}) == 0, "KdS Killing derivative")
    print("PASS  exact normalized U, dz=i_xi U (4), CKY (24), Killing,"
          " xi/c=d_tau-i b d_psi, c^3=M0/(M-i n), KdS derivative (6)")


if __name__ == "__main__":
    print(f"python-flint {flint.__version__}, 8 free indeterminates, integer coefficients")
    check_curvature()
    check_current()
