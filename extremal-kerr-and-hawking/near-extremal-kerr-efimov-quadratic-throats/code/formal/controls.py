from pathlib import Path
import re,subprocess,hashlib
s=Path('Tower.lean').read_text()
assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|sorryAx)\b',s)
cases=[
 ('center_top','atTop atTop','atTop atBot'),
 ('ratio','exp (-π/s)','exp (π/s)'),
 ('decay','𝓝 0','𝓝 1'),
 ('finite_cut','c ≤ law','c ≥ law'),
 ('crossing','g x = n*π','g x = n*π+1'),
 ('accumulation','𝓝 0) :=','𝓝 1) :='),
 ('infinite_roots','}.Infinite','}.Finite'),
 ('true_ratio','exp (-π/s)','exp (π/s)'),
 ('first_order','4*(s^2+1/4)','4*(s^2+1/2)'),
 ('matsubara','card = 2','card = 1'),
 ('multiplicity','1+2*k','1+3*k'),
 ('static_jump','z^(n+2) = -z^n','z^(n+2) = z^n'),
 ('signed_jump','-(p-q) = 1','-(p-q) = 2'),
 ('product_sign','x < 0','x > 0')]
names=re.findall('^theorem (\\w+)',s,re.M)
assert names==[c[0] for c in cases]
prefix='import Tower\nopen Real Filter Topology Tower\nopen Set (Icc)\n'
def compile_file(name,data):
 Path(name+'.lean').write_text(data)
 q=subprocess.run(['lean','-j2',name+'.lean'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240)
 if name!='Bad' and q.returncode:raise ValueError(q.stdout)
 return q
ax=compile_file('Audit',prefix+''.join('#print axioms Tower.'+name+'\n' for name in names)).stdout
print(ax,flush=True)
for name in names:
 m=re.search(r"'Tower\."+name+r"' depends on axioms: \[([^\]]*)\]",ax)
 assert m and set(m[1].split(', '))<={'propext','Classical.choice','Quot.sound'},name
def test(name,a,b,bad):
 i=s.index('theorem '+name+' ')
 j=s.find('\n\n',i)
 part=s[i:j if j>0 else s.index('end Tower')]
 assert part.index(a)<part.index(':= by')
 return (part.replace(a,b,1) if bad else part).replace('theorem '+name,'theorem check_'+name)+'\n'
compile_file('Good',prefix+''.join(test(*c,False) for c in cases))
print('BASELINES',len(cases),flush=True)
for c in cases:
 data=prefix+test(*c,True)
 q=compile_file('Bad',data)
 m=re.search(r'^Bad.lean:(\d+):\d+: error.*',q.stdout,re.M)
 if q.returncode!=1 or not m or int(m[1])<data[:data.index(':= by')].count('\n')+1 or re.search('unknown (identifier|constant|module)|unexpected token|maximum heartbeats|stack overflow|interrupted|ambiguous',q.stdout,re.I):
  raise ValueError(str(c)+'\n'+q.stdout)
 print('REJECT',c[0],repr(c[1:]),m[0],flush=True)
print('REJECTED 14/14')
