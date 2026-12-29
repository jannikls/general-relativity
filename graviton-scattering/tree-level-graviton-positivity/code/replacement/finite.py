"""Exact rational Haar projections for the common poles of the two-scale amplitude."""
from math import comb, factorial
from pathlib import Path
import sys
import csv
from flint import fmpz, fmpz_poly as Poly, fmpq as Q, ctx
ctx.threads = 1

def product(start, end, N):
    """Integer polynomial proportional to the truncated open-string residue."""
    if start == end:
        return Poly([1])
    if end == start + 1:
        return Poly([start, -N])
    mid = (start + end) // 2
    return product(start, mid, N) * product(mid, end, N)

def moments(p, K):
    """Exact integrals of x^k [p(x)/p(0)]^2 on [0,1] by clearing denominators."""
    coeffs = (p * p).coeffs()
    length = len(coeffs)
    scale = fmpz(1)
    for i in range(1, length + K + 1):
        scale = scale.lcm(i)
    denom = coeffs[0] * scale
    weights = [scale // i for i in range(1, length + K + 1)]
    return [Q(sum(a * b for a, b in zip(coeffs, weights[k:])), denom)
            for k in range(K + 1)]

def project(M, p):
    assert len(M) > p.degree()
    return sum(a * b for a, b in zip(M, p.coeffs()))

def jac(k, a, b):
    """P^(a,b)_k(1-2x) by its finite binomial sum."""
    return Poly([(-1)**i * comb(k+a,k-i) * comb(k+a+b+i,i) for i in range(k+1)])

def check(n):
    x = Poly([0,1])
    maximum = 2*n + 2
    dense = moments(product(1,128*n,128*n), maximum+4)
    coarse = moments(product(1,n,n), maximum+4)
    # The denominator in the B entry divides the last factor of V_n.
    cut = moments(product(1,n-1,n),maximum+6) if n >= 2 else coarse
    beta = Q(4,10**7)
    candidates = []
    for j in range(maximum+1):
        if j in (1,3):
            continue
        if j % 2 == 0:
            basis = jac(j,0,0)
            A0 = project(dense,basis)
            A1 = project(coarse,basis*(n+1-n*n*x*(1-x))**2)/(n+1)**2
            D = Q(0)
            if j == 0:
                A1 += {1:7,2:-16}.get(n,0)
                D = beta*n*n*{1:Q(25,3),2:Q(80,3),3:Q(15)}.get(n,0)
            A = (1-beta**2)*A0 - beta**2*abs(A1) - D
            assert A0 > 0 and A > 0
            candidates.append((A/A0, j, 'A'))
        if j >= 4:
            basis = jac(j-4,0,8)*(1-x)**8
            B0 = project(dense,basis)
            B1 = (project(cut,basis*(n-1-(n*n+n)*x)**2)/(n-1)**2
                  if n >= 2 else 4*project(cut,basis))
            B = (1-beta**2)*B0 - beta**2*abs(B1)
            assert B0 > 0 and B > 0
            candidates.append((B/B0,j,'B'))
            if j % 2 == 0:
                I = project(coarse,jac(j-4,4,4)*x**4*(1-x)**4)
                C2 = (beta*n*n*I)**2 * Q(factorial(j-4)*factorial(j+4), factorial(j)**2)
                assert A*B > 2*C2
                candidates.append(((A*B-2*C2)/(A0*B0), j, 'mixed'))
    labels = ['A','B','mixed']
    counts = [sum(label == key for _,_,label in candidates) for key in labels]
    assert counts == [n+2,2*n-1,n]
    v,j,label = min(candidates)
    assert v > Q(8618,10000)
    return [n,*counts,j,label,int(v*2**48)]

def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    rows = [check(int(arg)) for arg in sys.argv[1:]] if len(sys.argv)>1 else []
    if not rows:
        for n in range(1,33):
            rows.append(check(n))
            print(','.join(map(str,rows[-1])),flush=True)
        assert [sum(row[j] for row in rows) for j in [1,2,3]] == [592,1024,528]
        assert min(rows,key=lambda row:row[-1])[0] == 3
        with Path(__file__).with_name('levels.csv').open() as f:
            saved = list(csv.reader(f))[1:]
        assert saved == [list(map(str,row)) for row in rows]
        print('PASS 32 levels and exact dyadic floors')
    else:
        for row in rows:
            print(','.join(map(str,row)))

if __name__ == '__main__':
    main()
