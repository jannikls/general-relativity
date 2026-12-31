"""One-sided grid margins, falsification of global monotonicity and a conditional interval test."""
from spin import Q, I, NODES, mesh, parse, reduce, Path, decimals
from math import isqrt, floor
import positive,negative

def audit():
    lines=Path('inputs/grid.tsv').read_text().splitlines()
    pos,neg=positive.verify(),negative.verify()
    data={}
    for lo,hi,first in [(80,87,positive.grid_first(80)),(87,100,negative.FIRST)]:
        data.update(parse([r for r in lines if lo<=int(r[2:4])<hi],
                         ['0.'+str(i) for i in range(lo,hi)],mesh(first,74)))
    assert len(data)==len(lines)==5967
    margins={}
    for i in range(80,100):
        a=Q(i,100)
        x=reduce(data,a,0)
        if i<87:
            margins[a]=x.lo-pos
        else:
            margins[a]=-x.hi-neg
        assert margins[a]>Q('1.45e-5')
        print('0.'+str(i),'+' if i<87 else '-',floor(margins[a]*10**12),'x 1e-12 F')
    def T(i):
        a=Q(i,100)
        d0=isqrt(floor((1-a*a)*10**36))
        d=I(Q(d0,10**18),Q(d0+1,10**18))
        return d**2*reduce(data,a,neg)/(16*I('3.1415926','3.1415927')*(1-d)**2)
    x,y,z=map(T,(87,90,95))
    assert y.hi<min(x.lo,z.lo)
    print('T at .87, .90, .95',*[decimals(r,12) for r in (x,y,z)],'global monotonicity false')
    return margins

def chord_test(margins,vals):
    # This proves a sufficient condition and its numerical slack, not its hypothesis.
    margins={**margins,NODES[0]:vals[0].lo,NODES[-1]:-vals[-1].hi}
    xs=sorted(margins)
    cells=[]
    def lower_root(x):
        k=Q(isqrt(floor(x*10**60)),10**30)
        assert k>0 and k*k<=x
        return k
    for a,b in zip(xs,xs[1:]):
        if a==NODES[0] and b==NODES[-1]:
            continue
        r=2*(lower_root(margins[a])+lower_root(margins[b]))**2/(b-a)**2
        cells.append((r,a,b))
    assert len(cells)==20
    r,a,b=min(cells)
    assert r>Q('1.67') and a==NODES[-1] and b==Q('.87')
    print('Conditional only: all',len(cells),'outside cells pass for one-sided second derivative cost 1.67')
    print('Bottleneck',a,b,'certified sufficient cost',floor(r*10**7),'/1e7')
    return cells

if __name__=='__main__':
    import spin
    chord_test(audit(),spin.samples())

def chord_rows(cells):
    yield 'a\tb\tsign\tconditional_upper_bound_for_signed_F_second\n'
    def exact(a):
        u=a*10**11
        assert u.denominator==1 and 0<u<10**11
        return ('0.'+str(int(u))).rstrip('0')
    for r,a,b in cells:
        sign='+' if b<=NODES[0] else '-'
        assert (sign=='+' or a>=NODES[-1])
        cap=(ceil_fraction(r*10**7)-1)
        assert Q('1.67')<Q(cap,10**7)<r
        yield f'{exact(a)}\t{exact(b)}\t{sign}\t{cap//10**7}.{cap%10**7:07d}\n'

def ceil_fraction(x):
    return -floor(-x)
