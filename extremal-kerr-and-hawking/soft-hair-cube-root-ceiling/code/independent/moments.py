"""Exact polynomial integrals for the cap frame."""
from fractions import Fraction as F
from math import comb

def integral(poly):
    return sum(F(a, k+1) for k, a in enumerate(poly))

def deriv(poly):
    return [i*poly[i] for i in range(1,len(poly))]

def square(poly):
    out = [F(0)]*(2*len(poly)-1)
    for i, a in enumerate(poly):
        for j, b in enumerate(poly):
            out[i+j] += a*b
    return out

phi = [1,-4,6,-4,1]
p = deriv(phi)
I = integral([0]+square(p))
assert I == F(2,7) and integral(phi) == F(1,5)
assert integral([0,0]+square(deriv(p))) == F(144,105)
assert integral([0]+square(deriv([0]+p))) / I == F(4,5)
print('polynomial cap moments exact')

# Compute the physical-space integral directly, with no Mellin transform.
for ell in range(2,65):
    a = [F((-1)**j*comb(ell,j)*comb(ell+j,j),2**j) for j in range(ell+1)]
    left = [F(0)]+[v*integral([0]*j+phi) for j,v in enumerate(a)]
    right = [c*sum(v*F(2**(j+k+1),j+k+1) for j,v in enumerate(a))
             for k,c in enumerate(phi)]
    assert right[0] == 0
    q = sum(v*F(2**j,j) for j,v in enumerate(square(left)) if j)
    q += sum(v*F(1,2**j*j) for j,v in enumerate(square(right)) if j)
    rho = (ell-1)*ell*(ell+1)*(ell+2)*q/(4*I)
    assert 0 < rho <= 1 and 1-rho <= F(18,5*ell**2)
    if ell in [2,3,4,8,16,32,64]:
        print('degree',ell,'direct frame eigenvalue',rho)
print('direct spectral checks 2..64 passed')

