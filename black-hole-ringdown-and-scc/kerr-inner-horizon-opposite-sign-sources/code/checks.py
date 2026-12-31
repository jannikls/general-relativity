"""Cross-check full coverage of both Linux node sets and ancillary records."""
from certify import read, balls, Q, Path, re
import sys
sys.path.insert(0,'src')
import monotone as m
assert __debug__
sets=[]
for host in ('linux-A','linux-B'):
    text=[read(n+'-'+host) for n in ('nodes-left','nodes-right','fine')]
    for b in (256,512):
        sets.append(m.check(text,b)[0])
    t=read('ties-'+host)
    assert t.count('BEGIN ')==4 and t.count('FINAL ')==4
    for log in text[:2]+[t]:
        assert 'Linux x86_64 virtual_limit_KiB=1800000' in log
        assert 0<int(log.split('maxrss_kib=')[1])<1800000
    base=m.read
    try:
        m.read=lambda k:base(k.replace('linux-A',host))
        m.ties()
    finally:m.read=base
for x in m.xs:
    assert max(t[x].lo for t in sets)<=min(t[x].hi for t in sets)
assert read('nodes-right-linux-B').split('BEGIN 512 ')[0]==read('nodes-right-linux-B-256')
print('PASS 48 auxiliary integrations, 8 rounding tests')
extra=read('lean-extra')
assert 'Lean (version 4.37.1,' in extra
probes=re.findall(r'^REJECT (\w+) range\((\d+), (\d+)\)',extra,re.M)
errs=[int(x) for x in re.findall(r'<stdin>:(\d+):\d+: error:',extra)]
assert len(set(x for x,_,_ in probes))==6
assert all(any(int(a)<=i<int(b) for i in errs) for _,a,b in probes)
assert all(any(int(a)<=i<int(b) for _,a,b in probes) for i in errs)
assert 'PASS standard axiom lists' in extra
num=read('numerical')
for b in (256,512):
    assert set(re.findall(rf'^CONTROL {b} mut_(\w+)',num,re.M))=={'good','goodsoft'}
    changed=re.findall(rf'^REJECT {b} mut_(\w+)',num,re.M)
    assert len(changed)==10 and set(changed)==set('radius upper high bad_node wrong_scale wrong_sign twice thermal missing_mode weaken_tail'.split())
assert len(re.findall(r'^EXACT ',read('mathcheck'),re.M))==25
assert len(re.findall(r'^PASS ',read('mathcheck'),re.M))==35
print('PASS 6 more Lean tests, 20 compiled numerical changes, 25 reductions, 35 inequalities')
g=read('guards')
counts=re.findall(r'^RANGE (\d) pos (\d+) upper (\d+) depth (\d+)',g,re.M)
assert [tuple(map(int,t)) for t in counts]==[(0,128,0,0),(1,363,180,1),(2,335,133,0),(3,118,26,0)]
assert balls(g.split('SUPER RATIO ')[1])[0].lo>Q('1.375')
assert balls(g.split('minP ')[1])[0].lo>Q('.8147')
for row in g.splitlines():
    if row.startswith('TRACE '):
        assert balls(row)[0].hi < (Q('-5.57') if row.split()[2]=='1' else Q('18.095'))
assert g.count('TRACE ')==4
assert balls(read('softcheck').split('TAIL ')[1])[0].hi<Q('9.751e-13')
p=balls(read('qualitative').split('two-piece proof ')[1])
assert p[0].hi<Q('.719') and p[1].hi<Q('1.574') and p[2].hi<Q('15.748') and p[3].lo>Q('.5129')
print('PASS independent derivative guards and two-piece imaginary-potential bound')
for file in Path('.').rglob('*.md'):
    for path in re.findall(r'\]\(([^)]+)\)',file.read_text()):
        if '://' not in path:assert (file.parent/path.split('#')[0]).exists(),(file,path)
