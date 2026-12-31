"""Evaluate derivatives of the integrated Gaussian overlap in CENTER variables.
Calculate the Pauli matrix coefficients of int A A' A directly, before integration by parts."""
import flint as fl
from flint import arb,ctx
from functools import lru_cache
from itertools import product
from pathlib import Path
import re,sys

def require(val):
    if not val: raise ArithmeticError("failed ball test")

def evaluate(bits):
    ctx.prec=bits
    centers=[(arb(a)/10,arb(c)/10) for a,c in [(-9,-4),(0,10),(13,7)]]
    @lru_cache(None)
    def overlap(idx,orders):
        b=tuple(centers[i][0] for i in idx)
        if sum(orders)==0:
            s=sum(t*t for t in (b[i]-b[(i+1)%3] for i in range(3)))
            return (arb.pi()*2/3).sqrt()*(-s/6).exp()*centers[idx[0]][1]*centers[idx[1]][1]*centers[idx[2]][1]
        i=next(i for i,n in enumerate(orders) if n)
        k=list(orders); k[i]-=1
        g=(b[i]-sum(b)/3)*overlap(idx,tuple(k))
        for j,c in enumerate(k):
            if c:
                sub=k[:];sub[j]-=1
                g+=c*(arb(1)/3-int(i==j))*overlap(idx,tuple(sub))
        return g
    def integral(p):
        return sum(overlap(t,p) for t in product(range(3),repeat=3))
    # sigma_a sigma_b sigma_c = delta_ab sigma_c + delta_bc sigma_a - delta_ac sigma_b.
    coeff=[arb(0),arb(0)]
    for a,b,c in product(range(2),repeat=3):
        v=integral((2*a,2*b+1,2*c))
        if a==b:coeff[c]+=v
        if b==c:coeff[a]+=v
        if a==c:coeff[b]-=v
    i1,i2=integral((1,1,1)),integral((1,2,2))
    for a,b in zip(coeff,[i2,i1]):require(a.is_finite() and b.is_finite() and (a+2*b).contains(0))
    limit=(2*sum(x*x for x in coeff)).sqrt()
    B=arb(126)/5
    k=arb(2)**-80
    tail=arb(2).sqrt()*B**4*k*(k*B).exp()/24
    require(limit>arb(1123879)/10**6 and limit<arb(1123880)/10**6 and 0<tail<arb(1966)/10**23)
    values=[i1,i2,*coeff,limit,tail]
    print("python-flint",fl.__version__,"bits",bits)
    keys=["I1","I2","sigma1","sigma2","limit_F","majorant_at_2^-80"]
    for key,v in zip(keys,values):
        require(v.rel_accuracy_bits()>=bits-30)
        print(key,v.str(70 if bits==256 else 146),v.rel_accuracy_bits())
    for name in ['logs/B.arb','logs/A.arb','logs/C.arb',sys.argv[1]]:
        block=Path(name).read_text().split('precision '+str(bits)+' bits')[1].split('precision ')[0]
        for key,v in zip(keys,values):
            match=re.search(r'^'+re.escape(key)+r' (\[.*?\])',block,re.M)
            require(match and v.overlaps(arb(match.group(1))))
        print(name,"all 6 intervals overlap")
ctx.threads=1
evaluate(256);evaluate(512)
