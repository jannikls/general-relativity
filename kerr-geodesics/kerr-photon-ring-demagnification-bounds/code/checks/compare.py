"""Independent transcript check with exact rational endpoints, separate from verify.py."""
from fractions import Fraction as Q
from pathlib import Path
import re, hashlib, collections
def extract(blob,prec):
    assert blob.count('BEGIN '+prec+'\n')==blob.count('END '+prec+'\n')==1
    section=blob.split('BEGIN '+prec+'\n')[1].split('END '+prec+'\n')[0]
    digest=hashlib.sha256(section.encode()).hexdigest()
    assert digest+'  '+prec+'.tsv' in blob
    return section,digest
def parse(s):
    out={}
    for line in s.splitlines():
        k,v=line.split('\t')
        assert k not in out
        if v.startswith('['):
            assert v.endswith(']')
            x,e=map(Q,v[1:-1].split(' +/- '))
        else:
            x,e=Q(v),0
        assert e>=0
        out[k]=(x-e,x+e)
    assert len(out)==10201
    return out
def common(a,b):
    assert a.keys()==b.keys()
    d={k:(max(a[k][0],b[k][0]),min(a[k][1],b[k][1])) for k in a}
    for k,(l,u) in d.items(): assert l<=u,k
    return d
def rejected(label,call):
    try: call()
    except AssertionError: print('rejected',label)
    else: raise RuntimeError(label)
if not __debug__: raise RuntimeError("Enable assertions")
manifest={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in Path("src").iterdir() if f.is_file()}
src=Path("src/Proof.lean").read_text()
assert not re.search(r"\b(sorry|axiom|admit|unsafe|native_decide)\b",src)
t=Path("evidence/lean.log").read_text()
assert manifest['src/Proof.lean']+'  Proof.lean' in t
assert 'version 4.37.1,' in t and t.endswith('\nPASS\n')
p=t.split('mutating')[0]
assert 'warning:' not in p and 'error:' not in p
theorems=re.findall('^theorem (\\w+)',Path('src/Proof.lean').read_text(),re.M)
assert len(theorems)==len(set(theorems))==20
for name in theorems:
    assert p.count(f"'RingLaw.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]")==1
bad=re.findall('^REJECTED (Bad\\w+\\.lean)$',t,re.M)
assert len(set(bad))==len(bad)==9
for f in bad: assert re.search(re.escape(f)+r':\d+:\d+: error:',t)
print('Lean 20/20 axiom lists verified and 9/9 mutation diagnostics verified')
d={}
for line in Path('data/bounds.tsv').read_text().splitlines()[1:]:
    k,l,h=line.split('\t')
    assert k not in d and Q(l)<=Q(h)
    d[k]=(Q(l),Q(h))
assert len(d)==10201
print(collections.Counter(k.split('/')[0] for k in d))
reference={('darwin', '256'): '0798cf659b1efb172e740fe21d40ef49c464bfcfb8f764faebfa6bece9a79415', ('darwin', '512'): 'b1f479856aac0edc9d9fc1236472562987a76667accbc1cfb83e9d5f6dcd5109', ('linux-a', '256'): 'cd13bfabab60723a583391bad8f5068bc31550c01ffd21383932987a96ef3b31', ('linux-a', '512'): 'b1f479856aac0edc9d9fc1236472562987a76667accbc1cfb83e9d5f6dcd5109', ('linux-b', '256'): 'cd13bfabab60723a583391bad8f5068bc31550c01ffd21383932987a96ef3b31', ('linux-b', '512'): 'b1f479856aac0edc9d9fc1236472562987a76667accbc1cfb83e9d5f6dcd5109'}
joint=None
for h in ['darwin','linux-a','linux-b']:
    new=Path('evidence',h+'.log').read_text()
    assert 'ARITHMETIC VERIFIED' in new and new.count('PASS 10201\n')==2
    for f in 'balls.hpp kerr.hpp static.hpp finite.hpp run.cpp seeds.tsv'.split():
        assert manifest['src/'+f]+'  '+f in new
    for tag in ['inner','annulus','twin','factor']:
        assert 'MUTATION FAILED AS EXPECTED '+tag in new
    for bits in ['256','512']:
        s,digest=extract(new,bits)
        assert digest==reference[h,bits]
        u=parse(s)
        common(u,d)
        joint=u if joint is None else common(joint,u)
        print(h,bits,digest,len(u),'matches reference digest, intersects published table')
assert joint==d
print('EXACT equality with all 10201 published intervals, 61206 fresh entries')
rejected('dropped row',lambda:parse(s.split('\n',1)[1]))
rejected('duplicate',lambda:parse(s+s.splitlines()[0]))
for k in ['bound/gamma','twin/KerrDelta','twin/KerrTau','witness/1/error2','sky/9999/90/0/gamma']:
    rejected('disjoint '+k,lambda:common(d,{**u,k:(0,0)}))
print('PASS')
