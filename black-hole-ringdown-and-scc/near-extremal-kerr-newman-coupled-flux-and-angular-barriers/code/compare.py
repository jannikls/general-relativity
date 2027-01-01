if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Check a new numerical run independently of cached log digests."""
from pathlib import Path
import math,re
from flint import ctx,arb
ctx.threads=1
ctx.prec=512
def get(name):return Path('results',name+'.log').read_text()
def rows(name,kind):return [r.split() for r in get(name).splitlines() if r.startswith(kind+' ')]
def template(part,name):return Path(part,'evidence',name+'.log').read_text()
def values(line):return [arb(t) for t in re.findall(r'\[[^]]+\]',line)]
def table(s):
    out={}
    for l in s.splitlines():
        if not l.startswith('result '):continue
        row=l.split()
        key=tuple(map(int,row[1:4]))
        a,b,d=values(l)
        assert (a/b-1).overlaps(d) and key not in out
        out[key]=(a,b,d)
    return out
for tag,n,ref in [('tower-modes',28,'modes'),('tower-extra',6,'extra'),('tower-connections',8,'connections'),('tower-extend',3,'extend'),('adjoint256',4,'repeat'),('adjoint512',4,'full'),('alternate',2,'repeat')]:
    t=table(get(tag))
    refdata=table(template('tower','arm/'+ref))
    assert len(t)==n
    if tag!='alternate':assert t.keys()==refdata.keys()
    else:assert set(t)=={(256,0,3),(256,1,3)}
    for k,data in t.items():
        assert all(m.overlaps(r) for m,r in zip(data,refdata[k])),(tag,k)
        if tag.startswith('adjoint') or tag=='alternate':
            assert data[-1]<0 and data[-1].rad()<arb('1e-10')
    if tag.startswith('adjoint') or tag=='alternate' or tag=='tower-connections':
        assert len(rows(tag,'kind'))==3*n
        for l in get(tag).splitlines():
            if l.startswith('kind '):
                ratio,cf,tail=values(l)
                assert ratio<1 and cf<1 and tail.is_finite()
            if l.startswith('adjoint norm sum'):
                assert values(l)[1]<arb('1e-55')
        if tag!='tower-connections':assert len(rows(tag,'adjoint'))==n
    print(tag,n,'triples overlap')
assert get('defect').count('179 paired coefficient tests PASS')==4
assert get('legacy').count('1.8211772395464e-39')==3
unsafe,safe=rows('radius','qr')
assert float(unsafe[6])<1e-30 and abs(float(safe[6])-2.98678834)<1e-7
assert len(rows('angular','qr'))==39 and len(rows('deeper','qr'))==24
for line in rows('angular','qr'):
    if line[1:5]==['1','10','72','.29']:
        assert 10.3<float(line[8])<10.4
        break
else:raise AssertionError('missing angular diagnostic')
for tag,count in [('qr',4),('two',2),('alt',3),('edge',3)]:
    got=rows(tag,'sum')
    ref=[r.split() for r in template('flux',('arm-' if tag in ['qr','two'] else '')+tag).splitlines() if r.startswith('sum ')]
    assert len(got)==len(ref)==count
    for r,s in zip(got,ref):
        assert len(r)==len(s)==15 and list(map(float,r[1:10]))==list(map(float,s[1:10]))
        assert all(abs(float(a)-float(b))<3e-7 for a,b in zip(r[11:],s[11:]))
        if r[1] in ('0.002','0.01'):assert float(r[12])>0>float(r[13])
for kind,n in [('root',21),('ray',3),('map',18),('env',25),('high',12)]:
    data=rows('qrscan',kind)
    assert len(data)==n
    if kind in ('root','ray'):assert all(abs(float(v[6 if kind=='root' else 4]))<3e-8 for v in data)
    else:
        ref=[r.split() for r in template('flux','qrscan').splitlines() if r.startswith(kind+' ')]
        for a,b in zip(data,ref):
            assert a[1:6]==b[1:6] and all(abs(float(x)-float(y))<2e-5 for x,y in zip(a[11:],b[11:]))
print('QR pairs, controls, grid and secant tolerances pass')
assert get('forms').count('forms PASS')==2
assert get('box').count('barrier PASS')==get('box').count('cone and geometry PASS')==2
for t,s in [('vertical from 3 W .5', '.922'),('low C 30 ','.275'),('real from 3 ','.142')]:
    lines=[x for x in get('box').splitlines() if x.startswith(t)]
    assert len(lines)==2
    for l in lines:
        assert (values(l)[1] if t.startswith('vertical') else values(l)[0])<arb(s)
assert get('independent').endswith('PASS\n') and get('barrier').endswith('PASS\n')
assert get('connection').count('Gauss residual')==3
assert len(rows('reconstruct','floor55'))==48
assert rows('reconstruct','floor55')==[s.split() for s in template('flux','arm-arb').splitlines() if s.startswith('floor55 ')]
for tag,ref in [('thermal','thermal'),('nodes','nodes'),('boundaries','astro'),('direct','direct')]:
    assert get(tag)==template('flux','arm-'+ref),tag
tiny=[r.split() for r in get('flux-modes').splitlines() if r.split()[1]=='1e-9']
assert len(tiny)==15 and max(abs(float(x)) for r in tiny for x in r[7:] if x!='NA')<1.564e-6
assert len(rows('stress','axis'))==10
assert len(rows('axis_range','tail=16'))==18
print('Directed bounds, fixed-mode checks, thermal and mass model receipts pass')

