"""Live check with exact axiom-set validation and distinct proof challenges."""
from pathlib import Path
import subprocess as sp,re,hashlib
import os; lean=os.environ.get("LEAN","lean")
version=sp.check_output([lean,'--version'],text=True)
print(version,flush=True)
if not re.search(r'version 4\.37\.1\b',version): raise SystemExit('wrong Lean')
path=Path('proofs/Bounds.lean')
original=path.read_text()
def require(test):
    if not test: raise RuntimeError('proof check failed')
require(not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide|sorryAx)\b', original))
names=re.findall(r'^theorem (\w+)',original,re.M)
require(len(set(names))==len(names)==10)
def run(f):
    print(f,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
    proc=sp.run([lean,'-j2','-DwarningAsError=true',str(f)],stdout=sp.PIPE,stderr=sp.STDOUT,text=True,timeout=240)
    print(proc.stdout,flush=True)
    return proc
base=run(path)
require(base.returncode==0 and 'sorry' not in base.stdout)
reports=re.findall(r"'Bounds\.(\w+)' depends on axioms: \[(.*?)\]",base.stdout)
require(sorted(n for n,ax in reports)==sorted(names))
require(all(set(ax.split(', '))=={'Classical.choice','Quot.sound','propext'} for n,ax in reports))
# Every false change has a real counterexample. None changes imports or proof tactics.
cases=[
 ('window','r * I < B','r * I ≤ B'),
 ('belowCut','hl : 0 < L','hl : 0 ≤ L'),
 ('targetWindow','p / K ≤ r','p / K < r'),
 ('feasible','↔ lo < U','↔ lo ≤ U'),
 ('blueNoGo','< 13 / 10^10','< 451 / 10^10'),
 ('lowTilt','r ≤ 36/1000','r ≤ 72/1000'),
 ('radiationBudget','(3/10-gw)','(3/10-2*gw)'),
 ('mdPair','p < 1','p < 2'),
 ('duration','4000 < b','4300 < b'),
 ('weakPeak','red ≤ 6','red ≤ 7')]
for name,a,b in cases:
    start=original.index('theorem '+name+' ')
    end=original.index(':= by',start)
    head=original[start:end]
    require(head.count(a)==1)
    f=Path('challenge_'+name+'.lean')
    f.write_text(original[:start]+head.replace(a,b)+original[end:])
    print('CHANGE',name,a,'->',b)
    test=run(f)
    require(test.returncode==1)
    m=re.search(r'^'+re.escape(str(f))+r':(\d+):\d+: error: (Tactic|unsolved goals|linarith|Type mismatch|Application type mismatch|type mismatch|simp)',test.stdout,re.M)
    until=original.find('\ntheorem ',end)
    require(m and original[:end].count('\n')+1 <= int(m[1]) <= original[:until].count('\n')+1)
    print('REJECTED independent',name,flush=True)
print('Independent Lean checks PASS')
