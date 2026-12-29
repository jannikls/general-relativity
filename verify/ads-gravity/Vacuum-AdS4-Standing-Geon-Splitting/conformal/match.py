if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Phase 2 normalization and independent Arb interval comparison."""
from flint import fmpq as Q, arb,ctx
from pathlib import Path
import re,subprocess
def compare():
    if not __debug__:raise RuntimeError('requires assertions')
    root=Path('../standing')
    ctx.prec=512
    a=list(map(Q,Path('A.out').read_text().split()))
    other=list(map(Q,Path('B.out').read_text().split()))
    target={}
    for line in (root/'coefficients.tsv').read_text().splitlines()[1:]:
        k,q,p=line.split()
        target[k]=[Q(q),Q(p)]
    # read sealed shear from the result
    sealed=Path('result.txt').read_text()
    shear=Q(re.search(r'block b (\S+)',sealed).group(1))
    w2=a[0]*144
    m2=a[1]*144
    shift=[(x-y*12**4)/(2*m2) for x,y in zip(target['mass4/pi'],a[4:6])]
    print('amplitude conversion |e_ind|=12e(1+delta e^2), delta',shift)
    b=shear*144
    c4=[3*(a[j]-other[j]*Q(9,16))*12**4 for j in [2,3]]
    bc=[b*v for v in c4]
    w4=[v*12**4+2*w2*u for v,u in zip(a[2:4],shift)]
    items={'mass2/pi':[m2,0],'omega2':[w2,0],'omega4':w4,'b':[b,0],'c4':c4,'b*c4':bc}
    for key,v in items.items():
        assert target[key]==v,(key,v,target[key])
        print(key,'exact equality',v)
    val=arb(bc[0])+arb.pi()**2*bc[1]
    kappa=(-val).sqrt()
    assert kappa.overlaps(arb(re.search(r'times (\[.*\])',sealed).group(1))*12**3)
    print('512-bit kappa',kappa)
    text=(root/'certificate.txt').read_text()
    for name,value in [('b*c4',val),('sqrt(-b*c4)',kappa)]:
        row=next(row for row in text.splitlines() if row.startswith(name+' '))
        l,h=map(int,re.search(r'\[(-?\d+),(-?\d+)\]e-25',row).groups())
        assert l<value*10**25<h
        print(name,'strictly inside published endpoints',l,h,'times 10^-25')
if __name__=='__main__':compare()
