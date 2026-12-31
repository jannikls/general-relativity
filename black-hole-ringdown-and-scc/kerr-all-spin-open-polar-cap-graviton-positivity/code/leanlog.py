"""Reconcile each reported axiom list, module source hash and paired mutant."""
import re,sys,hashlib
from pathlib import Path
src=Path('lean')
logs=Path(sys.argv[1])
def check(ok,why):
 if not ok: raise ValueError(why)
for stem,n in [('base',28),('new',5)]:
 s=(logs/(stem+'.log')).read_text()
 check('Lean (version 4.37.1,' in s and not re.search('sorry|error:',s,re.I),stem)
 mods=re.findall(r'^([0-9a-f]{64})  (\w+)\.lean$',s,re.M)
 check(len(set(mods))==n and [f for h,f in mods]==re.findall('^PASS (\\w+)$',s,re.M),mods)
 names=[]
 for h,f in mods:
  raw=(src/(f+'.lean')).read_bytes()
  check(hashlib.sha256(raw).hexdigest()==h,f)
  if stem=='new':names+=re.findall(r'^theorem (\w+)',raw.decode(),re.M)
 print(stem,len(mods),'hashes equal and modules built')
 if stem=='new':
  allnames=[]
  for row in s.splitlines():
   if row.startswith("'Polar."):
    name,msg=row[7:].split("' ",1)
    check(msg in ('does not depend on any axioms','depends on axioms: [propext, Classical.choice, Quot.sound]'),row)
    allnames.append(name)
  check(len(set(names))==122 and sorted(names)==sorted(allnames),len(allnames))
  print(len(names),'complete axiom checks',s.count('does not depend on any axioms'),'axiom-free')
ctl=(src/'Controls.in').read_text().splitlines(True)
errors=set(map(int,re.findall(r'^Changes.lean:(\d+):\d+: error:',(logs/'diagnostics.log').read_text(),re.M)))
check('PASS Controls' in (logs/'controls.log').read_text(),'control')
n=0
for row in (src/'changes.tsv').read_text().splitlines():
 name,l,h,old,new=row.split('\t');i,j=int(l)-1,int(h)
 segment=''.join(ctl[i:j]);check(segment.startswith('theorem broken_'+name+' ') and old in segment and any(i<x<=j for x in errors),name)
 ctl[i:j]=segment.replace(old,new,1).splitlines(True); n+=1
check(n==52 and ''.join(ctl)==(src/'Changes.in').read_text(),'mutant mismatch')
print('52 exact replacements with local errors')
