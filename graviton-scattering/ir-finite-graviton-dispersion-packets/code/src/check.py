"""Read all decimal Arb enclosures as exact rationals."""
from fractions import Fraction as F
from pathlib import Path
import re,hashlib
base=Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit("Verification requires Python assertions enabled")
def read(host,bits):
    rows=(base/'evidence'/f'{host}-{bits}.tsv').read_text().splitlines()
    assert rows[0].startswith(f'# bits={bits} ') and rows[0].endswith('threads=1')
    assert rows[-1]=='# PASS'
    out={}
    for line in rows[1:-1]:
        name,value=line.split('\t')
        assert name not in out
        m=re.fullmatch(r'\[([^ ]+) \+/- ([^ ]+)\]',value)
        val,rad=map(F,m.groups()) if m else (F(value),F(0))
        assert 0<=rad<=max(1,abs(val))*F(1,10**28)
        out[name]=(val-rad,val+rad)
    print(host,rows[0],len(out))
    return out
tables=[read(h,p) for h in ('runA','runB','runC') for p in (256,512)]
anchor=tables[0]
assert len(anchor)==296
assert all(t.keys()==anchor.keys() for t in tables)
for key in anchor:
    assert max(t[key][0] for t in tables)<=min(t[key][1] for t in tables),key
for key in ['K64_difference','H120_difference']:
    assert all(t[key][1]<0 for t in tables)
def contains(name,num):
    assert all(t[name][0]<=num<=t[name][1] for t in tables)
for key,num in zip(['a','b','c','f','A','C'],[F(1,120),F(1,4480),F(1,80640),F(1,1013760),F(221,26880),F(1,4608)]):
    contains(key,num)
for key,num in [('cap100_lo',3600),('cap100_hi',4400),('cap_Xmax',2880)]:
    contains(key,num)
# Cross-host agreement cannot diagnose a common bad log or slice.
# For ln 2 = 2 atanh(1/3), bound the tail by 9/8 times its first term.
base_log=sum(F(2,(2*j+1)*3**(2*j+1)) for j in range(140))
log_err=F(9,4*281*3**281)
for k in (8,12,16,20,24,32,48,64):
    contains(f'k{k}_log',k*base_log)
    contains(f'k{k}_log',k*(base_log+log_err))
for t in tables:
    sl,su=t['S']
    assert 0<sl<=su
    for i in range(101):
        l,r=t[f'cap{i}_lo']
        assert (1-r/3600)**5 <= (1-F(i,100))**4 <= (1-l/3600)**5
        l,r=t[f'cap{i}_hi']
        scale=(9-9*F(i,100))**4
        assert ((l-4400)/400)**5 <= su*scale and ((r-4400)/400)**5 >= sl*scale
exact=(base/'evidence/exact.log').read_text()
assert exact.endswith('PASS\n') and 'additional rational spot checks 708' in exact
contains('K64_difference',F(re.search('J64 finite sign (.*)',exact)[1]))
print(len(anchor),'common intersections across all six tables, finite negative witness matches exact arithmetic')
lean=(base/'src/Moments.lean').read_text()
log=(base/'evidence/lean.log').read_text()
assert 'version 4.37.1,' in log and 'replaying Moments' in log
assert hashlib.sha256(lean.encode()).hexdigest() in log
names=re.findall('^theorem (\\w+)',lean,re.M)
assert len(names)==52
for n in names: assert f"'Grav.{n}' depends on axioms: [propext, Classical.choice, Quot.sound]" in log
assert 'sorryAx' not in log and 'PASS 24 live rejections' in log
for i in range(1,25):
    m=re.search(rf'^REJECT {i} (\w+)   (.+) -> (.+)\n([a-f0-9]+)  Bad{i}.lean\nBad{i}.lean:(\d+):\d+: error:',log,re.M)
    name,old,new,digest,line=m.groups()
    start=lean.index('theorem '+name+' ')
    end=lean.index('\n\n',start)
    assert old in lean[start:end]
    assert lean[:start].count('\n')+1<=int(line)<=lean[:end].count('\n')+1
    bad=lean[:start]+lean[start:end].replace(old,new,1)+lean[end:]
    assert hashlib.sha256(bad.encode()).hexdigest()==digest
print('52 axiom lists and all 24 mutant digests and failure locations match')
print('PASS')
