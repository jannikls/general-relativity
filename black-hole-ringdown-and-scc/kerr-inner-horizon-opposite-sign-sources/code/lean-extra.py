"""Compose six additional adversaries, leaving proof scripts intact. Use a configured Mathlib environment."""
import re, pathlib,subprocess
root=pathlib.Path('.')
s=(root/'lean/Screen.lean').read_text()
names=re.findall('^theorem (\\w+)',s,re.M)
old=pathlib.Path('logs/lean.log').read_text()
assert len(set(names))==64 and 'sorryAx' not in old
assert re.findall(r"^'KerrScreen\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",old,re.M)==names
mutants=[
 ('opposite_sign_and_gauge','0.25 <','0.27 <'),
 ('shift_from_slope','r=c-E','r=c+E'),
 ('hw_area_boundary','/64','/32'),
 ('length_law','(w-s-r)','(w-s+r)'),
 ('mean_response','g-2*w*k','g+2*w*k'),
 ('shear_rotation','(a*y+b*x)','(a*y-b*x)')]
t=s+'\nnamespace KerrScreen\n'
spans={}
for name,src,dst in mutants:
 body=s.split('theorem '+name+' ',1)[1].split('\ntheorem ',1)[0].split('\n\n',1)[0]
 assert body.count(src)==1
 first=t.count('\n')+1
 t+='theorem probe_'+name+' '+body.replace(src,dst)+'\n\n'
 spans[name]=range(first,t.count('\n')+1)
r=subprocess.run(['bash',str(root/'src/lean.sh')],input=t+'end KerrScreen\n',text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
print(r.stdout)
assert r.returncode==1 and '4.37.1' in r.stdout
msgs=re.findall(r'<stdin>:(\d+):\d+: error: (.*)',r.stdout)
assert all(('unsolved goals' in e or 'linarith failed' in e or 'ring expressions not equal' in e) and any(int(i) in z for z in spans.values()) for i,e in msgs),msgs
for name,x in spans.items():
 assert any(int(i) in x for i,e in msgs),name
 print('REJECT',name,x)
print('PASS standard axiom lists and six further live rejections')
