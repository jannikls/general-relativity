if not __debug__:raise SystemExit('assertions needed')
import re,subprocess
from pathlib import Path
s=Path('axioms').read_text()
rows=re.findall(r"'((?:Bridge|SmallSpin)\.\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",s)
assert len(dict(rows))==43,(rows,s)
for n,L in rows:assert set(filter(bool,L.split(', ')))<={'propext','Quot.sound','Classical.choice'},(n,L)
print('ALL 43 AXIOM REPORTS AND INTERFACE TESTS OK')
cases=[
('combined','FromSpin G P W (2675/6037)','FromSpin G P W (2674/6037)'),
('combined','le_total a (18700/37469','le_total a (18701/37469'),
('combined','𝓝[<]','𝓝[≤]'),
('combined','3*W','4*W'),
('newBridge','0.553387','0.553388'),('newBridge','0.267387','0.267388'),
('Bounds','0.010339','0.010340'),('Bounds','0.009387','0.009388'),
('Matter','-0.143','-0.144'),('Matter','-0.628','-0.629'),
('west','8420000, 8560000','8420001, 8560000'),
('targetIfPaid','1.191','1.193'),
('far','0.194200872','0.194200873'),('far','0.193525004','0.193525005'),
('Matches','≤ allowance','≤ 100*allowance'),
('Window','0.00000933','0.00000932'),
('InRange','n = 3','n = 4')]
for j,(scope,old,new) in enumerate(cases):
 m='Bridge' if j<12 else 'SmallSpin'
 src=Path(m+'.lean').read_text()
 start=re.search(r'^(?:theorem|def|structure) '+scope+r'\b',src,re.M).start()
 pos=src.index(old,start)
 path=f'Break{j}.lean'
 Path(path).write_text(src[:pos]+new+src[pos+len(old):])
 r=subprocess.run(['lean','-j2',path],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 t=r.stdout
 print(scope,old,'=>',new,'rc',r.returncode,t[:650],flush=True)
 assert r.returncode==1 and re.search(r'^Break\d+\.lean:\d+:\d+: error:',t,re.M)
 assert not re.search('timeout|heartbeats|syntax|unexpected token|unknown (identifier|module)|stack overflow|out of memory',t,re.I)
print('REJECTED',len(cases))
