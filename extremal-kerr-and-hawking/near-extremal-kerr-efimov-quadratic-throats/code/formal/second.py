"""Independent, type-checked mutation suite. Runs in the fresh remote build."""
import re, subprocess
from pathlib import Path
src=Path('Tower.lean').read_text()
mutations=[
 ('center_top','0 < s','s < 0'),
 ('ratio','(n+1)','(n+2)'),
 ('decay','0 < s','s < 0'),
 ('finite_cut','0 < c','c < 0'),
 ('crossing','s*x - d','s*x + d'),
 ('accumulation','x n - center','x n + center'),
 ('infinite_roots','s*y - d','0*y - d'),
 ('true_ratio','-x (n+1)','-x (n+2)'),
 ('first_order','25/4','23/4'),
 ('matsubara','k ≠ 0','k = 0'),
 ('multiplicity','1+2*k','2+2*k'),
 ('static_jump','z^(n+4)','z^(n+3)'),
 ('signed_jump','-(p-q)=0','-(p-q)=1'),
 ('product_sign','-m < x','-m ≤ x')]
header='import Tower\nopen Real Filter Topology Tower\nopen Set (Icc)\n'
def compile_src(n,data):
 Path(n+'.lean').write_text(header+data)
 return subprocess.run(['lean','-j2',n+'.lean'],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=240)
spec=good=''
cases=[]
for name,old,new in mutations:
 text=src.split('theorem '+name+' ',1)[1].split('\n\n')[0].split('\nend Tower')[0]
 statement,proof=text.split(':= by',1)
 assert old in statement
 changed=statement.replace(old,new,1)
 lhs,rhs=changed.split(' :\n',1)
 spec+='def sig_'+name+' '+lhs+' : Prop :=\n'+rhs+'\n'
 good+='theorem base_'+name+' '+text+'\n'
 cases.append((name,old,new,'theorem mutant_'+name+' '+changed+':= by'+proof+'\n'))
for label,data in [('Signatures',spec),('Baseline',good)]:
 r=compile_src(label,data)
 if r.returncode:raise ValueError(r.stdout)
 print(label,'14/14')
for name,a,b,data in cases:
 r=compile_src('Mutant',data)
 errors=re.findall(r'^Mutant.lean:(\d+):\d+: error: (.*)',r.stdout,re.M)
 first=(header+data.split(':= by')[0]).count('\n')+1
 if r.returncode!=1 or not errors or int(errors[0][0])<first or re.search('unknown (identifier|constant|module)|unexpected token|maximum heartbeats|stack overflow|interrupted|ambiguous',r.stdout,re.I):
  raise ValueError(name+' '+r.stdout)
 print('REFUSE',name,repr((a,b)),*errors[0])
print('ALL 14 REJECTED')
