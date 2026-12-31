"""Repeat the finer direct grid and retry every unresolved radial evaluation."""
from pathlib import Path
import numpy as np,subprocess
def robust(b,t,p):
    x=np.stack([b,t,p],1).astype('f8')
    v=np.full(len(x),np.nan)
    for bits,prog in [(256,'./eval'),(512,'./wide'),(1024,'./wide')]:
        bad=~np.isfinite(v)
        if not bad.any():break
        q=subprocess.run([prog+str(J),str(bits),str(NP)],input=x[bad].tobytes(),capture_output=True,check=True)
        v[bad]=np.frombuffer(q.stdout)
        print('j',J,'precision',bits,q.stderr.decode().strip(),flush=True)
        if not np.isfinite(v).all():print('retry',x[~np.isfinite(v)][:10],flush=True)
    if not np.isfinite(v).all():raise ValueError("unresolved radial values")
    return v
s=Path('checks/prof.py').read_text()
a=s.index("if __name__")
exec(s[:a])
D=robust
exec(s[a:])
