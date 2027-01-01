import re,subprocess as sp,pathlib as pl,hashlib
mutations=[
('sum = 0','sum = 1'),('sum = 0','sum = 1'),('= 9 * Q','= 8 * Q'),('= -3/4','= 3/4'),
('Q ≤ 2 * ε','Q ≤ ε'),('≤ Q + 1','≤ Q'),('≤ 16 * a','≤ 15 * a'),('b < 0','b < -8*a'),
('K₁ + 4 * K₂','K₁ + 3 * K₂'),('4 * C','5 * C'),('4 * C','5 * C'),('↔ h < A / 2','↔ h < A / 3'),
('↔ h < A','↔ h ≤ A'),('1 = 1','1 = 0'),('0 = 0','0 = 1'),('≤ 2 * t','≤ t'),('9/13','8/13'),('8 * κ','9 * κ'),
('s^2) ≤ 1','s^2) ≤ 0'),('≥ a*b','> a*b'),('≤ q :=','< q :='),('+ 1/2','+ 1/3'),('g = 0 ∧','g = 1 ∧'),
('t < 0','0 < t'),('I < 0','0 < I'),('s ≤ 2','s < 2'),('16*n ≤','16*n <'),('n = 0 :=','n = 1 :='),
('1024','1025'),('3*H','2*H')]
s=pl.Path('Upstream.lean').read_text()+'\n'+pl.Path('Extension.lean').read_text().replace('import Mathlib','')
assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide)\b',s)
orig=pl.Path('Both.lean');orig.write_text(s)
def run(path):
    p=sp.run(['lean',str(path)],stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
    return p.returncode,p.stdout
r,log=run(orig);print(log)
assert r==0 and 'sorryAx' not in log
items=list(re.finditer(r'^theorem (\w+).*?:= by',s,re.M|re.S))
assert len(items)==len(mutations)==log.count('depends on axioms')+log.count('does not depend on any axioms')
for a in re.findall('depends on axioms: \\[(.*?)\\]',log,re.S):
    assert set(a.strip().split(', '))<={'propext','Quot.sound','Classical.choice'}
m=s; spans=[]
for i,(t,(a,b)) in enumerate(zip(items,mutations)):
    assert a in t[0],(a,t[0])
    spans.append((t.start(),t.end(),t[0].replace(a,b,1)))
for l,h,x in reversed(spans):m=m[:l]+x+m[h:]
m='\n'.join(l if not l.startswith('#print') else '' for l in m.splitlines())
f=pl.Path('Broken.lean'); f.write_text(m)
r,log=run(f);print('mutant SHA256',hashlib.sha256(m.encode()).hexdigest());print(log)
assert r!=0
errors=[int(x) for x in re.findall(r'Broken.lean:(\d+):\d+: error',log)]
lines=[s.count('\n',0,t.start())+1 for t in items]+[s.count('\n')+2]
for t,l,h,(a,b) in zip(items,lines,lines[1:],mutations):
    assert any(l<=k<h for k in errors),t[1]
    print('REJECT',t[1],l,h-1,repr(a),'->',repr(b))
print('ACCEPT',len(items),'REJECTED',len(items))
