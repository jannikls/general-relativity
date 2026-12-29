"""Reconstruct the numerical statements in the printed tables with exact fractions."""
from fractions import Fraction as F
import re
from pathlib import Path
from stokes import bounds, record
import geometry as geo
import intervals

def tabulated(root):
    p=root/'cert/geometry'
    data=root/'shot/records'
    sources=[(p/'bounds.txt').read_text()]+[(data/f).read_text() for f in ('r21.tsv','a2.tsv')]
    rows={key:bounds(val) for key,val in re.findall(r'^([QP]\d) (\S+)$','\n'.join(sources),re.M)}
    assert len(rows)==6
    return rows

def strides(root):
    h=(root/'cert/geometry/bounds.txt').read_text().splitlines()
    leaves=(root/'cert/geometry/leaves.tsv').read_text().splitlines()
    cols=(root/'cert/geometry/columns.tsv').read_text().splitlines()
    assert len(leaves)==2128 and len(cols)==1730
    assert len([r for r in h if r.startswith(('fall ','grid '))])==96
    counts=[0,0]
    for stride,n,g in [(48,1012,1730),(32,672,865)]:
        for i in range(stride):
            if stride==48:
                run=[l for l in leaves if int(l.split()[1])%stride==i]
                ids=[865*int(l.split()[1])+int(l.split()[2]) for l in cols]
                ids=[k for k in ids if k%stride==i]
                fh=next(l for l in h if l.startswith(f'fall {i} '))
                gh=next(l for l in h if l.startswith(f'grid {i} '))
                summary='4E<-1e-18'
                assert all(l.startswith('leaf') for l in run)
            else:
                d=root/'shot/records'
                fh,*run=(d/f's{i}.tsv').read_text().splitlines()
                gh,*grid=(d/f'g{i}.tsv').read_text().splitlines()
                ids=[int(l.split()[2]) for l in grid]
                assert all(l.split()[1]=='2' for l in grid)
                summary='fall-or-tail'
                for l in run:counts[['fall','tail'].index(l.split()[0])]+=1
            boxes=range(i,n,stride)
            assert {int(l.split()[1]) for l in run}==set(boxes)
            assert sorted(ids)==list(range(i,g,stride))
            depth=max(len(l.split()[2])-1 for l in run)
            assert fh==f'fall {i} stride={stride} boxes={len(boxes)}/{n} leaves={len(run)} depth={depth} {summary}',fh
            assert gh==f'grid {i} stride={stride} columns={len(ids)}/{g} Q<1e7 dQ<1e14',gh
    assert counts==[475,302]
    print('PASS 48 + 32 real and complex strides, 2128 + 475 + 302 leaves, 2595 columns')

def encloses(x,decimal):
    v=F(decimal)
    unit=F(1,10**len(decimal.split('.')[1]))
    assert v<=x[0]<=x[1]<=v+unit,(x,decimal)

def centers(rows):
    for j,(center,height,top) in enumerate([
        ('4.33738767997699435652','0.60218361113661763563','0.602183612'),
        ('14.10358440486898548586','0.18280788502562810077','0.182807886'),
        ('29.13121157571049023015','0.08841493607653448389','0.088414937')]):
        q,p=rows[f'Q{j}'],rows[f'P{j}']
        encloses(q,center)
        encloses(p,height)
        assert q[0] < geo.seeds[j]-F(1,2*10**76) < geo.seeds[j]+F(1,2*10**76) < q[1]
        assert p[1]<F(top)
    encloses(rows['Q2'],'29.13121157571049023015648')
    assert rows['Q2']==bounds('[291312115757104902301564813204112097888207,291312115757104902301564813204112097888208]e-40')
    assert rows['P2']==bounds('[884149360765344838942616323202,884149360765344838942616323203]e-31')
    print('PASS all six scalar table entries, seed brackets, upper targets and refined third center and height')

def coefficients():
    for law,numerator,limit in [('displayed',3888271790339754478801592806495683918197,'1.2e-50'),
                                ('shifted',92498101135107504781829217190587760364,'6.4e-49')]:
        x=record(law)
        assert tuple(u*10**40 for u in x['numerator'])==(numerator,numerator+1)
        assert x['J0.complement_error'][1]<F(limit)
        assert max(x[k][1] for k in ['Lipschitz','self.radius_ratio'])<F('0.829')
    v=record('sine')['Kmu']
    encloses((-v[1],-v[0]),'1.2024356221110640704')
    jump=record('shifted')['abs_half_jump']
    encloses(jump,'0.0083886498515865188')
    for u in jump:
        delta=F('0.008454')-u
        assert abs(delta-F('6.5350e-5'))<F('0.00005e-5') and delta>F('1e-5')
        assert abs(100*delta/F('0.008454')-F('0.773'))<F('0.0005')
        assert abs((F('0.00838866')-u)-F('1.015e-8'))<F('0.0005e-8') and abs(F('0.00838866')-u)<F('1e-7')
    print('PASS numerator tables, contraction, both complementary errors, curvature and half-jump comparisons')

if __name__=='__main__':
    coefficients()
    reference=tabulated(Path('..'))
    for root in (Path('..'),Path('../replication')):
        print('Geometry',root)
        strides(root)
        assert tabulated(root)==reference
        centers(tabulated(root))
        geo.p=root/'cert/geometry'
        geo.data=root/'shot/records'
        intervals.HERE=root/'cert'
        geo.cover()
        geo.columns()
        geo.shoot()
        intervals.transversality()
