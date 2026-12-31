from pathlib import Path
from flint import arb,ctx
from itertools import combinations
import hashlib
if not __debug__:
 raise RuntimeError("Run with assertions enabled")
ctx.prec=640
runs={}
for h in ['linux_a','linux_b','arm64']:
 log=Path('logs/'+h+'.log').read_text()
 assert 'CLEANED' in log
 for line in Path('results/'+h+'.tsv').read_text().splitlines():
  if line.startswith('RUN'):
   r=h+'_'+line[3:]
   assert r not in runs,r
   runs[r]={};continue
  name,v=line.split('\t');z=arb(v);assert z.is_finite() and name not in runs[r],name
  runs[r][name]=z
assert set(runs)=={host+'_'+str(bits) for host in ('arm64','linux_a','linux_b') for bits in (256,512)}
assert all(len(row)==814 for row in runs.values())
for (h,a),(k,b) in combinations(runs.items(),2):
 assert a.keys()==b.keys()
 for key in a:assert a[key].overlaps(b[key]),(key,h,k,a[key],b[key])
 print(h,k,len(a),'pairwise overlaps')
assert all('L_O4a.no.sim95.4900' in q for q in runs.values())
print('all six runs agree at the printed enclosure precision')
# Sanity checks against the independently integrated values already in the archive.
# The tolerance is for floating point agreement only. It has no statistical meaning.
from statistics import NormalDist
from math import sqrt
q=NormalDist().inv_cdf(.95)
lines=[line.split() for line in Path('results/independent.log').read_text().splitlines()]
def anchor(key,value):
    window=arb(str(value),str(abs(value)*1e-8))
    for label,row in runs.items():
        assert window.contains(row[key]),(key,label,value,row[key])
for j,flag in enumerate(('False','True')):
    holo,=[a for a in lines if a[:2]==['Holometer',flag] and float(a[2])>0]
    s5,=[a for a in lines if a[:3]==['S5',flag,'matched']]
    o4,=[a for a in lines if a[:2]==['grid_H_O4b.txt',flag]]
    h,dh,z=map(float,holo[3:])
    m,dm,p,g,_=map(float,s5[3:])
    assert abs(g-sqrt(dm*dm+p*p))<1e-10*g
    v=1/(1/dh**2+1/g**2)
    a=v*(h/dh**2+m/g**2)
    anchor(f'HoloShift.{j}.z1',z)
    anchor(f'HoloShift.{j}.floor95',max(0,h)+q*dh)
    anchor(f'S5.{j}.aug95',max(0,m)+q*g)
    anchor(f'S5.{j}.joint.floor95',max(0,a)+q*sqrt(v))
    anchor('H_O4b.'+('no','ir')[j]+'.sim95.4900',float(o4[5]))
pds,=[a for a in lines if a[:2]==['PDS','independent'] and float(a[2])==17000000]
anchor('PDS.f17000000',float(pds[3]))
print('11 headline quantities also agree with independent.log within 1e-8 relative')
l=Path('logs/lean.log').read_text()
assert 'BASE_OK' in l and 'CLEANED' in l and l.count('REJECT ')==4 and 'sorryAx' not in l.split('BASE_OK')[0]
assert hashlib.sha256(Path('proof/Audit.lean').read_bytes()).hexdigest() in l
assert l.split('BASE_OK')[0].count('depends on axioms')==Path('proof/Audit.lean').read_text().count('#print axioms')
assert l.split('BASE_OK')[0].count('depends on axioms')==21
assert all(('REJECT '+k+'\n') in l for k in ('zeta','action','coeff','cutoff'))
assert 'version 4.37.1,' in l
print('proof hash, axiom report, mutation count and cleanup checked')
