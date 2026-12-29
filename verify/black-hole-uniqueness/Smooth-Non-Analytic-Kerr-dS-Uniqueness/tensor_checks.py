import sys
if sys.flags.optimize:
    raise SystemExit("Unoptimized Python required")
from itertools import combinations, product
def require(ok, label):
    if not ok:
        raise RuntimeError(label)


def tensor_checks():
    import sympy as sp
    from functools import lru_cache
    print(f"SymPy {sp.__version__}, exact coefficient comparisons")
    # Arbitrary chiral and opposite-chirality symmetric trace-free endomorphisms.
    # Work in the three orthogonal chiral forms dt^dx-i dy^dz and cyclic.
    h = sp.Symbol("h")
    I = sp.I
    sign = [-1, 1, 1, 1]
    four = range(4)
    pairs = list(combinations(four, 2))

    def matrix(prefix):
        a,b,c,d,e = sp.symbols(prefix+"0:5")
        return sp.Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])

    def row(i,j):
        return sp.Matrix([int(i == 0 and j == k)-int(j == 0 and i == k)
                          - I*sp.LeviCivita(0,k,i,j) for k in range(1,4)])
    E = {(i,j): row(i,j) for i,j in product(four, repeat=2)}
    W, opposite = matrix("w"), matrix("q")

    def tensor(mat, minus=False):
        @lru_cache(None)
        def entry(a,b,c,d):
            left, right = E[a,b], E[c,d]
            if minus:
                left, right = left.conjugate(), right.conjugate()
            return -(left.T*mat*right)[0]
        return entry
    C, other = tensor(W), tensor(opposite, True)
    identity = tensor(sp.eye(3))

    @lru_cache(None)
    def R(a,b,c,d):
        return ((C(a,b,c,d)+other(a,b,c,d))/2 +
                h*sign[a]*sign[b]*(int(a==c and b==d)-int(a==d and b==c)))

    def comm(a,b,c,d):
        return sum(sign[p]*sign[q]*(
            R(q,b,p,a)*C(q,p,c,d)+R(q,p,p,a)*C(b,q,c,d)+
            R(q,c,p,a)*C(b,p,q,d)+R(q,d,p,a)*C(b,p,c,q))
            for p,q in product(four, repeat=2))
    target = tensor(6*h*W-6*W**2+2*sp.trace(W**2)*sp.eye(3))
    for (a,b),(c,d) in product(pairs, repeat=2):
        require(sp.expand(comm(a,b,c,d)-comm(b,a,c,d)-target(a,b,c,d)) == 0,
                f"wave component {a}{b}{c}{d}")
    print("PASS  all 36 chiral wave entries, 10 free Weyl coefficients and h")
    # Substitute a generic xi into the divergence trial for z nabla U.
    xi = sp.symbols("v0:4")
    U = lambda i,j: E[i,j][0]
    dz = [sum(xi[k]*U(k,i) for k in four) for i in four]

    def trial(a,c,d):
        return -sum(xi[k]*identity(k,a,c,d) for k in four)-dz[a]*U(c,d)
    for b,(c,d) in product(four, pairs):
        value = sum(sign[a]*(-dz[a]*(3*U(a,b)*U(c,d)+identity(a,b,c,d))+
                    trial(a,a,b)*U(c,d)+U(a,b)*trial(a,c,d)) for a in four)
        require(sp.expand(value) == 0, "CKY trial in Bianchi")
    print("PASS  Bianchi trial for arbitrary complex current, all 24 entries")
    # Test the uncontracted real-current commutator with both conjugate
    # parameters treated as algebraically independent.
    z,zb,m,mb = sp.symbols("z zb m mb")

    @lru_cache(None)
    def type_d(a,b,c,d):
        ident = identity(a,b,c,d)
        shape = 3*U(a,b)*U(c,d) + ident
        return (h*(ident+ident.conjugate())-m*shape-mb*shape.conjugate())/2

    def primary(a,b):
        return (z*(m-h)*U(a,b)+zb*(mb-h)*U(a,b).conjugate())/2
    for (j,i),(a,b) in product(pairs, repeat=2):
        lhs = sum(sign[k]*(primary(j,k)*identity(k,i,a,b)-
                           primary(i,k)*identity(k,j,a,b)) for k in four)
        rhs = z*sum(sign[k]*(type_d(k,a,j,i)*U(k,b)+
                             type_d(k,b,j,i)*U(a,k)) for k in four)
        require(sp.expand(lhs-rhs) == 0, f"primary commutator {j}{i}{a}{b}")
    print("PASS  real-current commutator, all 36 entries, independent conjugate symbols")
    # Compute the shifted equatorial Killing form from the metric dual,
    # including the r derivative of r^2 dpsi - dtau.
    r,a,M,u = sp.symbols("r a M u", positive=True)
    Q = (r**2+a**2)*(1-h*r**2)-2*M*r
    lam,mu = u**2/(u**2+a**2), 1/(u**2+a**2)
    G = sp.Matrix([[-Q+a**2, -a**2*r**2],[-a**2*r**2, a**2*r**4]])/r**2
    cov = G*sp.Matrix([lam,mu])
    k = cov.diff(r)/2
    electric = k[0]+k[1]/r**2
    magnetic_scaled = k[1]/(a*r**2)
    require(sp.cancel(electric-lam*(h*r-M/r**2)-a**2*mu/r)==0
            and sp.cancel(magnetic_scaled-a*mu/r)==0, "rotating derivative")
    at_root = -lam*Q.diff(r)/(2*r**2)+a**2*mu*(1-u**2/r**2)/r
    require(sp.cancel(electric-at_root-lam*Q/r**3)==0, "root reduction")
    print("PASS  Fang rotating time: equatorial electric and magnetic coefficients, root limits")


if __name__=="__main__":
    tensor_checks()
