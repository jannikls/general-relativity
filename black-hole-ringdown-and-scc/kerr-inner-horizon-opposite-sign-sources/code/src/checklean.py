import re, pathlib, subprocess, sys
s=pathlib.Path('lean/Screen.lean').read_text()
names=re.findall('^theorem (\\w+)',s,re.M)
assert len(names)>=30 and not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',s)
def run(t):
 return subprocess.run(['bash','src/lean.sh'],input=t,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
r=run(s+''.join('#print axioms KerrScreen.'+n+'\n' for n in names))
print(r.stdout,flush=True)
assert r.returncode==0 and 'sorryAx' not in r.stdout and 'error:' not in r.stdout
for n in names:
 assert 'KerrScreen.'+n in r.stdout
print('PASS',len(names),'theorems')
tests=[
 ('det_screen','1 - e^2','1 + e^2'),
 ('det_two_jet','k*l-j^2','k*l+j^2'),
 ('inverse_det_two_jet','1-4*t','1-3*t'),
 ('twist_split','w*q/2','w*q/3'),
 ('optical_trace','- 2*w^2','+ 2*w^2'),
 ('optical_skew','t*w :=','2*t*w :='),
 ('affine_rescale','c*t-cr','c*t+cr'),
 ('raychaudhuri','-s-2*w','-s+2*w'),
 ('sourced','-s-r-2*w','-s+r-2*w'),
 ('gauge_split','g\'-g = -x','g\'-g = x'),
 ('gauge_jet','+(1-x)^2','-(1-x)^2'),
 ('radiation','= c-s','= c+s'),
 ('fermi','= 0','= 1'),
 ('reflected','s-3*c','s-2*c'),
 ('hw_current','2*k*v*u','3*k*v*u'),
 ('hw_normalization','4*Real.pi*G','8*Real.pi*G'),
 ('hw_bulk_rate','2*k^2*c','3*k^2*c'),
 ('strong_split','-1.20 ∧','-1.30 ∧'),
 ('pole_bounds','-1.283','-1.281'),('bracket_width','9/10','8/10'),('rounding','2*10','3*10'),('secant_bounds','7 ≤','8 ≤'),
 ('certified_derivative','7.06 <','7.2 <'),('twelve_digit_root','0.949211779506','0.949211779505')]
# Disjoint declarations in a single fresh Lean process. Each must fail on its own lines.
t=s+'\nnamespace KerrScreen\n'
spans=[]
for n,a,b in tests:
 u=s.split('theorem '+n+' ',1)[1].split('\ntheorem ',1)[0].split('\n\n',1)[0]
 assert u.count(a)==1,(n,a)
 lo=t.count('\n')+1
 t+='theorem mutant_'+n+' '+u.replace(a,b)+'\n\n'
 spans.append((n,lo,t.count('\n')))
r=run(t+'end KerrScreen\n')
print(r.stdout)
assert r.returncode==1
assert "already been declared" not in r.stdout and "unexpected token" not in r.stdout
errors=[int(i) for i in re.findall(r'<stdin>:(\d+):\d+: error',r.stdout)]
assert all(any(lo<=i<=hi for n,lo,hi in spans) for i in errors)
for n,lo,hi in spans:
 assert any(lo<=i<=hi for i in errors),n
 print('REJECT',n,lo,hi)
print('PASS',len(spans),'mutants')
