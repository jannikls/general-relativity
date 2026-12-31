"""One false statement per copy. Reject runs that fail for infrastructure reasons."""
from pathlib import Path
import re,subprocess
src=Path('Certificate.lean').read_text()
assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',src)
changes=[
 ('cylinder_impossible','total = 8 * Real.pi','total = 0 * Real.pi'),
 ('schwarzschild_decrease','j^2/s^2 <','j^2/s^2 >'),
 ('strict_tangent','3 - 2/u <','4 - 2/u <'),
 ('rt_area','m^2 < A /','m^2 > A /'),
 ('rt_expansion','(h : k < 1)','(h : k > 1)'),
 ('printed_stability','0 < bounded +','0 > bounded +'),
 ('sixth_remainder','3/2*(t^4-1)','2*(t^4-1)'),
 ('twist_key','(q-1)^2 < 2*q*(g-1)','(q-1)^2 < 1/4*q*(g-1)'),
 ('twist_penrose','1+4*y ≤ m^2','1+5*y ≤ m^2'),
 ('improved_constant','4*(7736/10000)','4*(9/10)'),
 ('finite_gap','f < limit ∧','f > limit ∧'),
 ('physical_gap','+ c*J^4/R^6','+ 2*c*J^4/R^6')]
for name,a,b in changes:
    lo=src.index('theorem '+name+' ')
    end=src.index('\n\n',lo)
    block=src[lo:end]
    assert block.split(':= by')[0].count(a)==1 and block.index(a)<block.index(':= by')
    obj=Path('Mutant.lean')
    obj.write_text(src[:lo]+block.replace(a,b,1)+'\nend Audit\n')
    result=subprocess.run(['lean','-j4',str(obj)],capture_output=True,text=True,timeout=100)
    errors=re.findall(r'Mutant.lean:(\d+):\d+: error[^\n]*',result.stdout)
    assert result.returncode==1 and errors and min(map(int,errors))>src[:lo].count('\n'),(name,result)
    assert not re.search('timeout|unknown identifier|unexpected token|failed to load|panicked',result.stdout,re.I)
    print('REJECT',name,repr(a),'->',repr(b),'exit',result.returncode,flush=True)
    print(next(line for line in result.stdout.splitlines() if ': error' in line),flush=True)
print('All',len(changes),'live negative controls rejected')
