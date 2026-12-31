"""Small live proof replays and failure probes. No network required."""
from cert import *
from strip import band
from reduce import root, read, clocks
from collections import Counter
from decimal import Decimal
if not __debug__:raise RuntimeError('Assertions required')
def rejects(name,f):
    try:f()
    except (AssertionError,ArithmeticError,ValueError) as e:
        print('REJECTED',name,type(e).__name__);return
    raise RuntimeError(name)
def main():
    cases={r['id']:r for r in read('cases')}
    for name,d in cases.items():
        a=Decimal(d['a'])
        delta=1-a if name in ('DDlo','DDhi') else min(Decimal('0.1'),a/2,(1-a)/2)
        assert delta==Decimal(d['delta']),name
    print('PASS spin budgets',len(cases),'scenarios')
    for bits in (256,512):
        ctx.prec=bits
        for r in read('upstream_checks'):
            y=R(r['mu']);w=C(R(r['Re_w']),R(r['Im_w']))
            v=(2*w*w-y*y)/(y*y-w*w).sqrt()
            p=proof(dict(m=r['m'],label='reference',alpha=r['mu'],nuR=number(v.real),nuI=number(v.imag)),dict(cases['Cyg'],a=r['a']),bits)
            assert abs(w-C(R(p['Re']),R(p['Im'])))+2*R(r['absolute_radius'])<R(p['radius'])
            print('PASS reference',r['case'],bits,'Im',p['Im'])
        for r in read('first'):
            if r['label']!='peak' or r['id']!='M33':continue
            p=proof(r,cases['M33'],bits)
            assert p['decision']=='fast'
            # Second, original asymptotic terminal enclosure at the same decimal center.
            m=int(r['m']);a=R(cases['M33']['a']);y=R(r['alpha']);z=C(R(p['Re']),R(p['Im']))
            N=12000
            while True:
                try:tail(coeff(z,a,y,m,False),N);break
                except AssertionError:N*=2
            old=det(z,a,y,m,False,N)
            new=disk(z,a,y,m,p['N'])
            assert old.overlaps(new)
            b=band(r,cases['M33'],bits)
            assert R(b['wi_floor'])>clocks(cases['M33'],m)[-1]
            print('PASS M33',m,bits,'original vs unit-disk determinants overlap, strip floor',b['wi_floor'])
    rejects('wrong angular sector',lambda:angular(C(0),5))
    rejects('outside angular contour',lambda:angular(C(3),1))
    rejects('extremal',lambda:coeff(C('.2'),R(1),R('.3'),1,False))
    rejects('wrong infinity sheet',lambda:coeff(C('.3'),R('.9'),R('.2'),1,False))
    rejects('tail too short',lambda:disk(C('.02'),R('.9'),R('.02001'),1,2))
    rows=read('gw_remnants')
    assert len({r['event'] for r in rows})==122
    assert Counter(r['arxiv'] for r in rows)=={'2111.03606':36,'2508.18082':86}
    for r in rows:
        assert float(r['m1'])>=float(r['m2'])>0 and float(r['Mf'])>0
        assert 0<=float(r['chif'])-float(r['chif_minus']) and float(r['chif'])+float(r['chif_plus'])<=1.00001
    ps={r['key'] for r in csv.DictReader(open(root/'sources/primary.csv'))}
    for r in read('objects'): assert {r['M_source'],r['spin_source']}<=ps
    for r in read('gw_spins'):assert r['arxiv'] in ps
    s=json.load(open(root/'results/gw.json'))
    assert s['pooled']['n']==148 and s['main']['O4b_fixed']['n']==97
    assert s['main']['permutation_p']>.1 and s['main']['O4b_fixed']['delta_nats']<0
    assert len(list(csv.DictReader(open(root/'results/edge_tests.csv'))))==84
    log=(root/'logs/lean.txt').read_text()
    assert log.count('REJECTED ')==6 and 'sorryAx' not in log and '4.37.1' in log
    print('PASS catalog, population audit and Lean log invariants')
if __name__=='__main__':main()
