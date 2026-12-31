"""Independent, non-interval check of the full tower using a single Hurwitz series.
Reads all 992 published samples from one specified run. Normalize the monomials
at 160, not the numerical split point used in the Arb proof.
"""
from pathlib import Path
import math,sys,re
from mpmath import mp
mp.dps=270
P=248
def functional(r):
    # k >= 160, k = r mod 2. A closed-form binomial coefficient for every T_l.
    a=mp.mpf(160+r)/2
    # Use polygamma for relative accuracy even when the unscaled sum is < 1e-900.
    moment=[80**(2*d)*mp.psi(2*d+3,a)/(16*math.factorial(2*d+3)) for d in range(P)]
    w=[moment[0]]
    for n in range(1,P):
        w.append(mp.fsum((-1)**(n-d)*4**d*n*math.comb(n+d,2*d)*moment[d]/(n+d) for d in range(n+1)))
    if not (max(map(abs,w))<mp.mpf('4.2e-8')): raise ValueError('invalid Chebyshev moment')
    with mp.workdps(65):
        cos=[mp.cospi(mp.mpf(i)/(2*P)) for i in range(4*P)]
        return [(w[0]+2*mp.fsum(w[l]*cos[(l*(2*i+1))%(4*P)] for l in range(1,P)))/P for i in range(P)]
if len(sys.argv)<2:
    raise SystemExit('usage: tower.py RUN.sum [RUN.sum ...]')
W=[functional(0),functional(1)]
print("mpmath 270 dps unsplit analytic moments at k >= 160, 65 dps DCT")
mp.dps=65
for name in sys.argv[1:]:
    print(name)
    samples={}
    seen=set()
    for line in Path(name).read_text().splitlines():
        if line.startswith('sample '):
            _,j,i,v=line.split(maxsplit=3)
            key=int(j),int(i)
            if key in samples or key[0] not in (0,1,2,4) or not 0<=key[1]<P:
                raise ValueError(f'{name} duplicate or unknown sample {key}')
            samples[key]=mp.mpf(v.strip('[]').split()[0])
        if line.startswith('aggregate '):
            j=int(line.split()[1])
            if j in seen or j not in (0,1,2,4):
                raise ValueError(f'{name} duplicate or unknown aggregate {j}')
            seen.add(j)
            target=mp.mpf(line.split(' high ')[1].lstrip('[').split()[0])
            total=mp.fsum(samples[j,i]*W[1-j%2][i] for i in range(P))*(2 if j else 1)
            print("j",j,"aggregate high",mp.nstr(total,35),"absolute midpoint discrepancy",mp.nstr(abs(total-target),7))
            if not (abs(total-target)<mp.mpf('1e-30')): raise ValueError(f'{name} spin index {j} high sum mismatch')
    if seen!={0,1,2,4}: raise ValueError(f'{name} missing aggregate')
    if not (len(samples)==4*P): raise ValueError(f'{name} incomplete sample grid')
print("PASS")
