from pathlib import Path as P
A=P("A");B=P("B")
import re,hashlib
s=P('evidence/live.log').read_text()
allnames=set()
for k,d,total,changes in [('A',A,106,29),('B',B,104,20)]:
 t=s.split('BEGIN '+k+'\n')[1].split('END '+k)[0]
 assert 'Lean (version 4.37.1,' in t and not re.search(r'\b(sorryAx|sorry|admit|panic|timeout)\b',t)
 assert all(l.startswith('Mutants.lean:') for l in t.splitlines() if 'error:' in l)
 src={}
 for f in sorted((d/'lean').iterdir()):
  if f.suffix!='.lean' and f.name not in ('lean-toolchain','check.sh'):continue
  assert hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name in t
  if f.suffix!='.lean':continue
  u=f.read_text()
  assert not re.search(r'\b(sorryAx|sorry|admit|axiom|unsafe|native_decide)\b',u)
  if f.stem not in ['Controls','Audit','Mutants']:
   a=re.findall(r'^theorem (\w+)',u,re.M)
   print(k,f.stem,len(a))
   for n in a:
    assert n not in src
    src[n]=u
 out=re.findall(r"^'YM\.(\w+)' (depends on axioms: \[propext, Classical.choice, Quot.sound\]|does not depend on any axioms)$",t,re.M)
 assert len(out)==len(src)==total and set(dict(out))==src.keys()
 print(k,'total',total,'axiom-free',sum('does not' in v for n,v in out),'shared',len(set(src)&allnames))
 allnames.update(src)
 def extract(name):return (d/'lean'/(name+'.lean')).read_text()
 v=extract('Mutants');w=extract('Controls')
 blocks=lambda x:re.split(r'^theorem test_',x,flags=re.M)[1:]
 errors=[int(x) for x in re.findall(r'^Mutants.lean:(\d+):\d+: error',t,re.M)]
 assert len(blocks(v))==len(blocks(w))==changes
 for a,b in zip(blocks(v),blocks(w)):
  n=a.split()[0];line=v[:v.index('theorem test_'+n+' ')].count('\n')+1
  assert 'theorem '+b.split('\n\n')[0] in src[n]
  assert a!=b and a.count('\n')==b.count('\n')
  found=[i for i in errors if line<=i<line+a.count('\n')]
  assert found
  print(k,n,'control passed, changed copy rejected at',found)
print('distinct names',len(allnames))
