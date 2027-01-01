"""Replay seven reported false theorem tests in temporary files with Mathlib on LEAN_PATH."""
from pathlib import Path
import tempfile, subprocess, re
cases = [
    ('Bondi','45*C-I/4','45*C+I/4'),
    ('Coefficients','-4*j.duv - T*j.val','-4*j.duv + T*j.val'),
    ('Coefficients','(r-2)*((-1) / (135*r*(3*r + 1)^2))','1 + (r-2)*((-1) / (135*r*(3*r + 1)^2))'),
    ('Radial','(-6*r^2 + 13*r - 2)','(-7*r^2 + 13*r - 2)'),
    ('Horizon','- 64/105*x^3*y^3','- 63/105*x^3*y^3'),
    ('Horizon','= 2*(a*c+b*d) ∧','= 3*(a*c+b*d) ∧'),
    ('Horizon','R*Q + (R*q-p)','R*Q - (R*q-p)'),
]
def variant(name, a, b):
    text=Path(name+'.lean').read_text()
    if a not in text: raise ValueError(a)
    return text.replace(a,b,1)
if __name__=='__main__':
    version=subprocess.check_output(['lean','--version'],text=True)
    if 'version 4.37.1' not in version: raise SystemExit(version)
    for name in dict.fromkeys(c[0] for c in cases):
        subprocess.run(['lean','-j1',name+'.lean'],check=True)
    with tempfile.TemporaryDirectory(dir='.') as folder:
        for i,case in enumerate(cases,1):
            script=Path(folder)/('Test%d.lean'%i)
            script.write_text(variant(*case))
            r=subprocess.run(['lean','-j1',str(script)],text=True,stderr=subprocess.STDOUT,stdout=subprocess.PIPE)
            if r.returncode!=1 or not re.search('unsolved goals|linarith failed|linarith.*failed',r.stdout,re.I):
                raise SystemExit(r.stdout or 'Unexpected acceptance or infrastructure failure')
            print(i,case[0],'REJECTED',case[1],'->',case[2])
