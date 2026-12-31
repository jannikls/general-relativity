"""Check one freshly generated product set against the published records."""
import sys,re
from pathlib import Path
from decimal import Decimal as D
if not __debug__:raise SystemExit('Verification requires assertions.')
system,path=sys.argv[1:]
assert system in ('alphaBox','betaBox','gammaBox')
source=Path('logs',system,'out')
out=Path(path)/'out'
budget=Path('src2/budget.hpp').read_text()
def caps(key):
    return list(map(int,re.search(key+r'\[20\]=\{([0-9,]+)\}',budget)[1].split(',')))
for b in ('256','512'):
    def fetch(k):
        t=(out/(b+'.'+k)).read_text()
        assert ' FAIL' not in t and 'FAILED' not in t
        return t
    for op in ('products','finiteproducts'):
        assert fetch(op)==(source/(b+'.'+op)).read_text()
    for op,tag,count in [('outer','net14 ',1),('finite_cover','row14 ',84)]:
        def entries(t):return sorted(x for x in t.splitlines() if x.startswith(tag))
        observed=entries(fetch(op))
        assert len(observed)==count and observed==entries((source/(b+'.'+op)).read_text())
    assert ' PASS' in fetch('outer')
    gain,*charges,net=map(int,next(x for x in fetch('outer').splitlines() if x.startswith('net14 ')).split()[1:])
    assert gain-sum(charges)>=560000000000 and 0<=net-gain+sum(charges)<=5
    def top(m):return D(m[0])+D(m[1])
    ball=r'\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]'
    k=re.findall(r'^cert (-?\d+) .*? C '+ball+r' ceiling (\d+) absolute '+ball+r' PASS$',fetch('k2'),re.M)
    assert [int(r[0]) for r in k]==list(range(-6,14))
    for j,r in enumerate(k):
        assert top(r[1:3])<int(r[3])==caps('ck')[j] and top(r[4:])<D('4e-11')
    iv=re.findall(r'^(\d+) (-?\d+) \[.*?\] '+ball+'$',fetch('iv'),re.M)
    assert [(int(i),int(j)) for i,j,*_ in iv]==[(i,j) for i in range(16) for j in range(-6,14)]
    assert all(0<D(a)-D(e)<=D(a)+D(e)<caps('ci')[int(j)+6] for _,j,a,e in iv)
    print(b,'identical products, 84 rows, outer ledger and 340 radial checks passed')
    assert 'rows done 84' in fetch('finite_cover')
    for key,limit in [('farm.9','.30303'),('farm.20','.65894'),('overlap.0','.34646'),('overlap.1','.06693')]:
        m=re.search(r'minimum rate (?:all tau )?'+ball,fetch(key))
        assert D(m[1])-D(m[2])>D(limit)
    for key,m in [('nodes','count 604800'),('grid','closed boxes 11980800'),('fark','11616 boxes'),('finite_angular','1300 angular slabs'),('tail','undecided by chart A 0 B1 0 B2 0'),('tailK','diff1'),('ellipse','order 210')]:
        assert m in fetch(key)
    if (out/(b+'.exterior')).is_file():assert fetch('exterior').strip().endswith('PASS')
    else:assert system=='alphaBox' and 'PASS all 64 strips' in fetch('sphere')
