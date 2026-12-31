"""Live negative checks. Every change is confined to the remote throwaway copy."""
from pathlib import Path
import sys,subprocess
for f,old,new in [('scaling','x=a*u/y**2','x=a*u/y**3'),('identities','12*b*p+9','12*b*p+8'),('tower','total=mp.fsum','total=2*mp.fsum'),('plot','assert v>0','assert v<0')]:
    p=Path('checks',f+'.py')
    src=p.read_text()
    if old not in src and f=='plot':
        old,new='if not (v>0)','if not (v<0)'
    if src.count(old)!=1: raise RuntimeError(old)
    try:
        p.write_text(src.replace(old,new))
        for mode in ('-B','-O'):
            res=subprocess.run([sys.executable,mode,str(p)]+(['logs/arm/256.sum'] if f=='tower' else []),capture_output=True,text=True)
            print(f,mode,res.returncode,res.stderr.splitlines()[-1:] or 'ACCEPT')
            if res.returncode and not any(k in res.stderr for k in ['AssertionError','ValueError','RuntimeError']):raise RuntimeError(res.stderr)
            if not res.returncode:raise RuntimeError(f)
    finally:
        p.write_text(src)
