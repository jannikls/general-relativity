"""Check fixed public numerical evidence and transcript digests."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from pathlib import Path
import math,re
hosts=['linux1','linux2','arm']
from hashlib import sha256
logdir = Path('evidence') if Path('evidence').is_dir() else Path('.')
def location(name):
    return logdir / name if name.endswith('.log') else Path(name)
inputs = [h+'-'+t+'.log' for h in hosts for t in
          ('arb','astro','direct','nodes','qr','thermal','two')]
inputs += [t+'.log' for t in ('modes','qrscan','summary','high','discrepancy',
           'mutations','axioms','controls','negative','rebuild','stress','axis')]
inputs += ['coefficients.md','alt.log','edge.log','grid.log','scan.log']
# This check is for the fixed reference data. Fresh calculations have their own tests.
seal = sha256()
for name in sorted(inputs):
    seal.update(name.encode() + b'\0' + sha256(location(name).read_bytes()).digest())
if seal.hexdigest() != '6f3b82ac0b441c4242ffe644d557c91336568d18c59d854c8629b2cb98ad48ae':
    raise SystemExit('reference data changed. Check SHA256SUMS and investigate.')
def read(name):return location(name).read_text()
def rows(h,f):return read(h+'-'+f+'.log').splitlines()
def sums(h,s):return [list(map(float,r.split()[1:])) for r in rows(h,s) if r.startswith('sum ')]
ref={}
allqr=[]
for h in hosts:
    arb=rows(h,'arb')
    assert [l for l in arb if l.startswith('precision')]==['precision 256','precision 512']
    floors=[tuple(l.split()[1:]) for l in arb if l.startswith('floor55 ')]
    assert len(floors)==48 and floors[:24]==floors[24:]
    if not ref:ref={(i,j):int(v) for i,j,v in floors}
    assert all(ref[i,j]==int(v) for i,j,v in floors)
    for tag,n in [('nodes',8),('thermal',10),('astro',52),('direct',8)]:
        rr=rows(h,tag)
        assert len(rr)==n and all('nan' not in s.lower() for s in rr)
        if tag=='nodes':
            assert all(x.split()[1:]==y.split()[1:] for x,y in zip(rr[:4],rr[4:]))
        if tag=='thermal':
            for line in rr:
                if line.startswith('bits'):continue
                q=list(map(float,line.split()))
                assert q[13]<q[15] and q[16]<244
        if tag=='direct':assert all('difference [+/-' in s for s in rr)
        if tag=='astro':assert sum(s.startswith('QG_cross') for s in rr)==4
        if tag in ('nodes','thermal','astro'):assert rr==rows(hosts[0],tag),tag
    for alg,n in [('qr',4),('two',2)]:
        a=sums(h,alg)
        assert len(a)==n
        for i,row in enumerate(a):
            assert len(row)==14 and all(map(math.isfinite,row))
            assert row[0]==(.002 if i<n//2 else .01)
            assert row[3:5]==([4,3] if alg=='qr' and i%2 else [3,2])
            d,l,p,e=row[0],row[2],row[11],row[12]
            assert ((d,l) in [(.002,.69),(.01,.73)]) and p>0>e
            assert abs(p-(.0353431 if d==.002 else (.2153082 if row[3]==3 else .2153005)))<3e-7
            assert abs(e-(-.0444369 if d==.002 else (-.0446868 if row[3]==3 else -.0446893)))<3e-7
        if alg=='qr':allqr.append(a)
    print(h,'Arb and Acb logs validated, two solver routes give both sign pairs')
for i in range(4):
    print('QR row',i,'spread P,Q',*[max(x[i][k] for x in allqr)-min(x[i][k] for x in allqr) for k in [11,12]])
    assert all(max(x[i][k] for x in allqr)-min(x[i][k] for x in allqr)<5e-11 for k in [11,12])
for name,label in [('pole','Pole'),('equator','Equator'),('mean','Mean'),('nu','Weyl')]:
    line=next(l for l in read('coefficients.md').splitlines() if l.startswith('| '+label+' |'))
    for tag,k in [('dalpha',2),('dlambda',3)]:
        val=line.split('|')[k].strip()
        print(name,tag,val)
        assert len(val.split('.')[1])==50
        assert int(val.replace('.',''))==ref[name,tag]//10**5
modes=read('modes.log').splitlines()
assert len(modes)==20
tiny=[r.split() for r in modes if r.split()[1]=='1e-9']
assert len(tiny)==15
assert all(abs(float(x))<1.564e-6 for line in tiny for x in line[7:] if x!='NA')
print('max abs slope residual at 1e-9',max(abs(float(x)) for line in tiny for x in line[7:] if x!='NA'))
q=read('qrscan.log').splitlines()
for name,count in [('env',25),('root',21),('ray',3),('map',18),('high',12)]:
    assert sum(x.startswith(name+' ') for x in q)==count
env=[abs(float(l.split()[5])) for l in read('summary.log').splitlines() if l.startswith(('env ','high '))]
assert 95.92<max(env)<95.93
assert len(read('high.log').splitlines())==41 and len(read('discrepancy.log').splitlines())==151
print('sampled maximum with L refinement',max(env))
assert 'theorems 152 new 112 positive controls 53 rejected mutated targets 53 checks OK' in read('mutations.log')
assert 'POSITIVE_EXIT=0' in read('rebuild.log') and 'error:' not in read('rebuild.log')

print('verified the theorem and mutation register, grid sizes, printed 50-place slopes')
