"""Cross-audit downloaded integrals. Execute on a numerical host."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from flint import arb as A,ctx,fmpq as Q
import json
ctx.prec=512
hosts=['alpha','beta','gamma']
def parse(f):
    def nodups(pairs):
        assert len(dict(pairs))==len(pairs)
        return dict(pairs)
    regions={}
    data=json.loads(f.read_text(),object_pairs_hook=nodups)
    for k,(a,b) in data.items():
        name=k.split('/')[0]
        if name not in regions: regions[name]=[A(0),A(0),set()]
        r=regions[name]
        r[0]+=A(a);r[1]+=A(b);r[2].add(k)
    for k,(a,b,s) in regions.items():
        assert s=={k} or s=={k+'/'+t for t in ('00','10','01','11')}
        assert a.is_finite() and b.is_finite() and not b<0
    expected=set('T10 T11 T12 T13 T+a T+b T-a T-b J20 J21 J2h0 J2h1 outer'.split())
    expected.update('J3%d%s'%(i,j) for i in range(4) for j in '012h')
    assert set(regions)==expected
    return regions
for kind,lower,upper in [('alt',454789882,454790865),('dist',147681139,147681678)]:
    group=[]
    for h in hosts:
        for b in (256,512):
            f=Path('data')/h/(kind+'-'+str(b)+'.json')
            d=parse(f)
            lo=-sum(r[0] for r in d.values())*3/8
            hi=lo+sum(r[1] for r in d.values())*3/8
            assert Q(lower,10**11)<lo and hi<Q(upper,10**11)
            group.append(d)
            print(f,'OK')
    for k in group[0]:
        for j in (0,1):
            common=group[0][k][j]
            for d in group[1:]: common=common.intersection(d[k][j])
            assert common.is_finite()
    print(kind,'nonempty common intersections for 2 x 29 region integrals across six runs')
arb=[Path('logs',h+'.arb').read_text().splitlines() for h in hosts]
for a in arb:
    assert len(a)==70 and a[1:27]==a[36:62] and sum('interval K21 on entire' in x for x in a)==2
    assert a[1:27]==arb[0][1:27] and a[28:35]==arb[0][28:35] and a[36:62]==arb[0][36:62] and a[63:]==arb[0][63:]
print('threshold and m=1 reports cross-host PASS')
