from pathlib import Path
import re,subprocess
src=Path('Certificate.lean').read_text()
names=re.findall('^theorem (\\w+)',src,re.M)
assert len(names)==len(set(names))==24
assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide|partial|implemented_by)\b',src)
def run(file):
    return subprocess.run(['lean','-j4',file],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240)
p=run('Certificate.lean')
print(p.stdout,flush=True)
lines=re.findall(r"'Audit\.(\w+)' depends on axioms: \[(.*?)\]",p.stdout,re.S)
assert p.returncode==0 and [n for n,_ in lines]==names and all(set(re.split(r',\s*',a))<={'propext','Quot.sound','Classical.choice'} for _,a in lines)
print('24/24 compiled; zero admissions; dependencies verified',flush=True)
edits=[
('total = 8','total = 0'),('s^2 <','s^2 >'),('3 - 2/u','4 - 2/u'),('m^2 < A','m^2 > A'),('h : k <','h : k >'),
(': 0 < S',': 0 > S'),('0 < bounded','0 > bounded'),('3/2*(t^4','2*(t^4'),('c ≤ a*b','c > a*b'),
('< 2*q*s^2','< q*s^2/4'),('< 2*q*(g-1)','< q*(g-1)/4'),('< 2*q*(g-1)','< 1/4*q*(g-1)'),('1+4*y ≤','1+5*y ≤'),
('8/15*y','1/15*y'),('error/(4*k)','error/(5*k)'),('7736/10000','9/10'),('106/125','107/125'),('f < limit','f > limit'),
('J ≤ x','J < x'),('1+4*y ≤','1+6*y ≤'),('+ c*J^4','+ 2*c*J^4'),('jerk/S -','jerk/S +'),(' = m ',' = 2*m '),('0 < scalar','0 > scalar')]
assert len(edits)==24
for n,(old,new) in zip(names,edits):
    i=src.index('theorem '+n+' ')
    j=src.index('\n\n',i)
    head=src[i:j].split(':= by')[0]
    assert head.count(old)==1,(n,head)
    f='Neg.lean'
    Path(f).write_text(src[:i]+src[i:j].replace(old,new,1)+'\nend Audit\n')
    p=run(f)
    print(n,old,'=>',new,'exit',p.returncode,'\n'+p.stdout,flush=True)
    locs=re.findall(r'Neg.lean:(\d+):\d+: error',p.stdout)
    assert p.returncode==1 and locs and min(map(int,locs))>src[:i].count('\n')
    assert not re.search(r'timeout|unknown identifier|unexpected token|failed to load|panicked|heartbeats|syntax error',p.stdout,re.I)
    print('REJECT',n,flush=True)
print('24/24 negative controls rejected')
