"""Check fixed public numerical evidence and transcript digests."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from pathlib import Path
import re,sys
from flint import ctx,arb
ctx.prec=512
ctx.threads=1
from hashlib import sha256
location = Path
inputs = ['evidence/'+h+'/'+t+'.log' for h in ('arm','linux1','linux2')
          for t in ('box','forms','modes','extra','qr','deeper','identity',
                    'connections','full','repeat')]
inputs += ['evidence/arm/'+t+'.log' for t in ('extend','defect','legacy')]
inputs += ['evidence/'+t+'.log' for t in ('mutations','axioms','controls','negative','rebuild')]
inputs += ['endpoints.md']
# This check is for the fixed reference data. Fresh calculations have their own tests.
seal = sha256()
for name in sorted(inputs):
    seal.update(name.encode() + b'\0' + sha256(location(name).read_bytes()).digest())
if seal.hexdigest() != '44f57c8854f791da057b6e425e3f1807f71a3b4fce09cea27a8290f0f886c7ee':
    raise SystemExit('reference data changed. Check SHA256SUMS and investigate.')
def read(n):
    v=Path(n).read_text()
    assert 'Traceback' not in v and 'nan' not in v.lower().split(),n
    return v
def results(raw):
    out={}
    for line in raw.splitlines():
        if not line.startswith('result '):continue
        row=line.split()
        key=tuple(map(int,row[1:4]))
        vs=[arb(v) for v in re.findall(r'\[[^]]+\]',line)]
        assert key not in out and len(vs)==3,line
        assert all(v.is_finite() for v in vs)
        assert (vs[0]/vs[1]-1).overlaps(vs[2]),line
        out[key]=vs
    return out
def compare(x,y,tol):
    assert len(x)==len(y)
    for v,w in zip(x,y):assert abs(v-w)<arb(tol),(v,w)
wanted={(0,3):'-.70632407966078',(0,8):'-.00032119635830',
        (1,3):'-.80866534211941',(1,10):'-.01060362052771'}
ref={}
hostdata={}
proofs={}
for h in ('arm','linux1','linux2'):
    base='evidence/'+h+'/'
    get=lambda f:read(base+f+'.log')
    for f in ('box','forms'):
        raw=get(f)
        assert raw==ref.setdefault(f,raw)
        if f=='box':
            assert raw.count('barrier PASS')==raw.count('cone and geometry PASS')==2
            assert raw.count('vertical from')==30 and raw.count('real from')==12
        else:assert raw.count('forms PASS')==2 and raw.count('min pivot')==6
        for b in (256,512):assert f'bits {b}' in raw
    modes=results(get('modes'))
    hostdata[h]=modes
    assert len(modes)==28
    for case,L in [(0,8),(1,10)]:
        for i in range(3,L+1):
            p=modes[256,case,i]
            q=modes[512,case,i]
            compare(p,q,'1e-14')
            compare(q,hostdata['arm'][512,case,i],'1e-21')
            compare(p,hostdata['arm'][256,case,i],'1e-21')
            if (case,i) in wanted:
                assert abs(q[-1]-arb(wanted[case,i]))<arb('1e-13')
    extra=results(get('extra'))
    assert len(extra)==6
    for case,L in [(0,8),(1,10)]:compare(extra[512,case,L],modes[512,case,L],'1e-20')
    for b in (256,512):
        assert abs(extra[b,2,3][2])<arb('3e-14')
        assert abs(extra[b,2,4][2])<arb('2e-16')
    qr=[line.split() for line in get('qr').splitlines() if line.startswith('qr ')]
    assert len(qr)==39
    for row in qr:
        k,i=map(int,row[1:3])
        if row[4]=='.29' and (512,k,i) in modes:
            compare(modes[512,k,i],list(map(arb,row[5:8])),'2e-9')
    deep=get('deeper').splitlines()
    assert len(deep)==24
    for line in deep:
        row=line.split()
        if row[2]=='28':assert abs(arb(row[7]))<arb('5e-8')
    ident=get('identity')
    assert 'threads 1' in ident
    ctl=[line.split() for line in ident.splitlines() if line.startswith('qr ')]
    assert len(ctl)==2 and arb(ctl[0][6])<arb('1e-30') and arb(ctl[1][6])>arb('2.98')
    st=results(get('connections'))
    assert len(st)==8
    for (b,k,i),xs in st.items():
        assert (k,i) in wanted
        compare(xs,modes[b,k,i],'1e-14')
    first=results(get('full'))
    second=results(get('repeat'))
    assert len(first)==len(second)==4
    rigorous={**first,**second}
    assert len(rigorous)==8
    assert set(rigorous)=={(b,k,i) for b in (256,512) for k,i in wanted}
    for (b,k,i),xs in rigorous.items():
        assert abs(xs[2]-arb(wanted[k,i]))<arb('1e-10')
        assert (k,i) in wanted
        compare(xs,modes[512,k,i],'1e-6')
        proofs.setdefault((k,i),[]).append((h,b,xs))
    print(h,'PASS 28 modes, 6 radius/corner repeats, 8 local-tail enclosures, 8 adjoint enclosures, 63 QR rows and 2 controls')
assert proofs.keys()==wanted.keys()
for pair,items in proofs.items():
    assert {q[1] for q in items}=={256,512}
    for _,_,x in items:
        for _,_,y in items:assert all(a.overlaps(b) for a,b in zip(x,y)),(pair,x,y)
    best=min(items,key=lambda q: q[2][-1].rad())
    print('six adjoint enclosures overlap',pair,'tightest discrepancy enclosure',best[0],best[1],best[2][-1].str(19))
assert len(results(read('evidence/arm/extend.log')))==3
assert read('evidence/arm/defect.log').count('179 paired coefficient tests PASS')==4
assert read('evidence/arm/legacy.log').count('1.8211772395464e-39')==3
assert '167 axiom checks PASS' in read('evidence/mutations.log')
assert 'PASS 64 paired rejections' in read('evidence/mutations.log')
print('PASS all archived checks')
