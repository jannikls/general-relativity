if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from pathlib import Path
import re
p=Path('lean')
for f in [*sorted(p.glob('Radial*.lean')),p/'Sources.lean']:
    txt=f.read_text().split('#print')[0]
    head,*thms=txt.split('theorem ')
    bad=[]
    for i,th in enumerate(thms):
        if f.stem=='Sources':
            if i>=8:break
            th=th.replace(' := by',' + r^3*l := by')
        else:
            th=th.replace(' = 0 := by',' + '+['r^2*v0','b*s*r^2*q0','b*s*w0','L*z0'][i]+' = 0 := by')
        bad.append('theorem mutant_'+th)
    Path('Bad'+f.stem+'.lean').write_text(head+''.join(bad)+'end Audit\n')
