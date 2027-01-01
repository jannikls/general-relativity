"""A direction-independent bound via Cauchy-Binet. Also check raw conventions."""
from spectrum import solve,ctx,R
from itertools import combinations
def det(r,s,t):
    a,b,c=r;u,v,w=s;x,y,z=t
    return a*(v*z-w*y)-b*(u*z-w*x)+c*(u*y-v*x)
for bits in (256,512):
    ctx.prec=bits
    rows=[]
    for l in [2,3]:
        _,_,cols=solve(l)
        rows.extend([[u.real for u in cols],[u.imag for u in cols]])
    G=sum(det(*t)**2 for t in combinations(rows,3))
    T=sum(x*x for r in rows for x in r)
    lob=(2*G.sqrt()/T)
    print('GRAM',bits,'det',G,'trace',T,'lower singular',lob,'max split factor',lob/R(2).sqrt())
    assert lob/R(2).sqrt()>R('0.071')
    # Convert the raw axial running constant using A=1+156 x/r^6.
    h=-R(31236)/49+39
    other=-391*R(125)/49*3/5
    assert (h-other).contains(0) and abs(h-other)<R('1e-60')
    print('CONVERSION',bits,'unrescaled axial master finite k (Love units)',h)
    print('M87 central 6.6e9 solar masses, formal only',
             *[(c/R('0.18')).root(p)/(R('6.6e9')*13271244*10**13/299792458**2/1000)
               for c,p in [(R(20)/729,4),(R(832)/19683,6)]])

