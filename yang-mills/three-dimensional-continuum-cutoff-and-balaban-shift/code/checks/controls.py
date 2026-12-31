"""Ward identity, fixed-width shape and signed comparison controls offline."""
from itertools import product
from pathlib import Path
from flint import fmpq as Q, arb, ctx
from math import prod
assert __debug__
R=Path(__file__).resolve().parents[1]
T=R
ctx.prec=512
fields={k:arb(v) for k,v in (line.split('\t') for line in (T/'block/intervals.tsv').read_text().splitlines())}
# Independent test of the constant field: a charge-r background translates
# the y component of internal momentum by r epsilon. Sum d''/d-(d'/d)^2
# at zero or pi where d'=0. No free Hessian differentiated in this test.
orbits={'000':1227072,'100':-157372,'110':4336,'111':1677,'200':6232,'210':336,'211':-6,
        '220':4,'221':-2,'300':-60,'310':-2,'311':1}
for L,expect in [(1,Q(25,48)),(2,Q(371,1200))]:
    Z=Q(0)
    for k in product(range(L),repeat=3):
        val=[0,0,0]
        for j in product(range(-3,4),repeat=3):
            c=orbits.get(''.join(map(str,sorted(map(abs,j),reverse=True))),0)
            s=1 if sum(u*v for u,v in zip(j,k))%2==0 else -1
            for i in range(3):val[i]+=s*c*j[1]**i
        assert val[1]==0 and val[0]>=393216
        Z-=Q(val[2],val[0])
    assert Z==expect
    assert fields[str(L)*3+'_flat.Z'].contains(Z)
    print('Constant background via log determinant translation, L',L,'sum Z',Z)
# Scalar cycle determinants. Stagger the order of sums and use hyperbolic
# cosines of inverse hyperbolic cosines instead of the doubling recurrence.
def logdet(a,b):
    f=[1-arb.cos_pi_fmpq(Q(2*j,b)) for j in range(b)]
    total=2*arb(a).log()
    for i,j in product(range(b),repeat=2):
        if i or j:total+=(4*((1+f[i]+f[j]).acosh()*(Q(a,2))).sinh()**2).log()
    return total
for n in (1,2,4,8,16,32,64,128):
    shape=2*logdet(n,2*n)-logdet(2*n,2*n)
    assert shape.rad()<arb('1e-110') and shape.overlaps(fields['shape.'+str(n)])
    if n>1:
        delta=8*arb(2).log()-4*(shape-last)
        assert delta.overlaps(fields['SU3.delta.'+str(n//2)])
        assert delta>0 if n==2 else delta<0
        print('SU3',n//2,'->',n,delta.str(22))
        if n==32:
            bound=3*delta/8+2*arb('1.0095').log()-arb('0.9999').log()
            assert bound.overlaps(fields['SU2.delta16.upper']) and bound<arb('-0.0011866')
            print('SU2 16 -> 32 conditional upper bound',bound.str(22))
    last=shape
assert fields['A.minimum']>arb('.000766') and fields['B.minimum']>arb('.0000999')
for B in [Q(11,4),Q(8707,2000)]:
    for s in [-B/2,-B/3,Q(0),B/2-Q(1,100000)]:
        for x in [B,B+Q(1,1000),B*2,100*B,10000000*B]:
            z=x; k=0
            while z>B:
                z=z/2+s;k+=1
                assert z>0 and k<=100
            assert z==2*s+(x-2*s)/2**k
            assert 2**k*min(B,B-2*s)<=2*x
    assert (B+Q(1,1000))/2-B/2-Q(1,1000)<0
    assert (B+1)/2+B/2>B
    print('Signed first passage endpoints and adversarial examples OK, B',B)
print('PASS')
