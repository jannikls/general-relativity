"""Exact rational rounding tests and identities used in the paper."""
import csv
from fractions import Fraction as Q
from pathlib import Path
from math import comb
from decimal import Decimal,localcontext

def values():
    if not __debug__: raise RuntimeError("Enable Python assertions")
    root=Path(__file__).resolve().parent
    with (root/"crossings.tsv").open() as f:
        rows=list(csv.reader(f,delimiter="\t"))[1:]
    out=["m\trank\tfour_D\ts_16\tq_16"]
    fine={}
    for m,j,h,left,right,s,q,chi in rows:
        L,U=map(int,(left,right))
        assert U==L+1 and 0<L<U<10**74//2
        a,b=Q(L,10**74-L),Q(U,10**74-U)
        # Exact squares of the two rounding walls, independent of Arb.
        def test(t,x,y,n):
            delta=Q(1,2*10**n)
            assert len(t.split('.')[1])==n and Q(t)>delta
            assert (Q(t)-delta)**2 < x <= y < (Q(t)+delta)**2
        test(s,a,b,68)
        test(q,1-b,1-a,68)
        with localcontext() as ctx:
            ctx.prec=90
            u,v=(format(Decimal(t),'.16f') for t in (s,q))
        test(u,a,b,16)
        test(v,1-b,1-a,16)
        out.append("\t".join((m,j,h,u,v)))
        fine[int(m),int(j),int(h)]=(s,q,a,b,L,U)
    assert len(fine)==8
    for key in [(3,0,9),(2,0,1),(2,0,0)]:
        s,q,a,b,L,U=fine[key]
        threshold=Q(9,100) if key[0]==3 else Q(3,25)
        assert Q(U,10**74)<threshold
        prefix=Q(s[:10])
        assert prefix**2<a<b<(prefix+Q(1,10**8))**2
    assert fine[3,0,9][-1]<fine[2,0,1][-2]<fine[2,0,0][-2]
    # Source-level numerical comparisons in the literature discussion.
    for key,column,d in [((2,0,0),0,"0.360"),((2,0,0),1,"0.9329"),
                         ((2,1,0),1,"0.66096"),((2,0,1),1,"0.94227")]:
        _,_,a,b,*_=fine[key]
        if column:a,b=1-b,1-a
        test(d,a,b,len(d.split('.')[1]))
    # Constants in the sign and comparison proofs.
    assert 1-6*Q(3,25)+4*Q(3,25)**2==Q(211,625)>Q(1,3)
    assert Q(25,4)-36*Q(9,100)>Q(9,4)
    assert Q(25,4)-36*Q(3,25)>Q(1,4)
    assert Q(3,2)*Q(3*6,5**2)>1
    for a,b,c in [(-Q(3,16),Q(1,3),Q(1,4)-Q(7,6)),(-Q(7,20),1,Q(1,4)-Q(19,15))]:
        assert 4*a+2*b+c<0 and 4*a+b<0
    assert Q(25,4)>Q(16,3) and Q(8,3)+Q(16,3)+Q(4,3)+4<24
    c=Q(4,5)
    assert c*c<Q(3,4)
    assert Q(3,4)/(4*c*c)+4*(1+1/(10*c))+Q(1,4)+1/c<24
    assert 2*comb(223,2)*Q(1,2)**221/(1-Q(51,100)) < Q(1,10**60)
    # Supertrace weights and extremal totals.
    assert 360*4**2==5760 and 60*6==360 and 14-2*(4+1)==4
    assert (8+180*3-30*5,-8-180*6+30*38)==(398,52)
    assert 180*3-30*18==180*9-30*54==0
    assert 4*398+52==1644 and Q(16*398,2880)==Q(199,90)
    assert Q(4*1644,2880)==Q(137,60)
    rn=Q(199,90)-2*Q(137,60)
    assert (rn,rn-3,rn-2,Q(199,90)-2)==(-Q(106,45),-Q(241,45),-Q(196,45),Q(19,90))
    return '\n'.join(out)+'\n'

if __name__=="__main__":print(values(),end="")
