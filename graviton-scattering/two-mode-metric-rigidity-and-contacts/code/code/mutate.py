"""Generate altered copies in the remote scratch directory only."""
from pathlib import Path
import sys,re
p=Path('lean/Rigidity.lean').read_text()
cases=[
('four_samples','-9/4 ∧','-8/4 ∧'),
('four_samples','216/125','215/125'),
('octic_det','4*a*c-b^2','4*a*c+b^2'),
('rotation','(X+2*z)','(X+3*z)'),
('real_kernel','4*a*c=b^2','4*a*c= -b^2'),
('pp_selection','n ≤ 4+N/2','n ≤ 3+N/2'),
('allowed','c ≤ 4','c ≤ 5'),
('shifted_growth','- 2*y = c','- 2*y = -c'),
('four_counts','(43,8)','(43,9)'),
('joint_kernel','(1) * x4 + (1) * x6','(1) * x6')]
out=p[:p.index('theorem four_samples')].replace('namespace Rigidity','namespace Mutations')
bounds=[]
for i,(th,old,new) in enumerate(cases,1):
    s=p if th!='joint_kernel' else Path('lean/Joint.lean').read_text()
    part=s[s.index('theorem '+th+' ' if 'theorem '+th+' ' in s else 'theorem '+th):]
    part=part.split('\n\n')[0].split('#print')[0]
    assert old in part
    part=part.replace('theorem '+th,'theorem mutant'+str(i),1).replace(old,new,1)
    start=out.count('\n')+1
    out+=part+'\n\n'
    bounds.append((start,out.count('\n'),th,old,new))
out+='end Mutations\n'
if sys.argv[1]=='generate':
    Path('lean/Bad.lean').write_text(out)
else:
    log=Path('bad.log').read_text()
    errors=[int(line) for line in re.findall(r'Bad.lean:(\d+):\d+: error',log)]
    assert errors and 'timeout' not in log and 'unknown identifier' not in log and 'unknown module' not in log
    for lo,hi,th,old,new in bounds:
        assert any(lo<=v<=hi for v in errors),(th,lo,hi)
        print('REJECTED',th,repr(old),'->',repr(new))
