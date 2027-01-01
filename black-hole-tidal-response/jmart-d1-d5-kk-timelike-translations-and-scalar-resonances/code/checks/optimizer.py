if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Measure termination of each candidate, avoiding any change to search parameters."""
from hashlib import sha256
from pathlib import Path
src=Path('reference/t1_fish.txt').read_bytes()
if sha256(src).hexdigest()!='4a9fbc35b3a46b3475169150d0920fb2894b180d4ca9a5e8cbf535fd33c010f3':
    raise ValueError('unexpected source')
s=src.decode().replace('except Exception: continue','except Exception: raise')
needle='; sols.append((-r2.fun,r2.x,np.sqrt(2*r.cost)))'
if s.count(needle)!=1: raise ValueError('instrumentation')
s=s.replace(needle,needle+'; print("EXIT",det,m1,m2,lm,q,r.success,r.nfev,r2.success,r2.nit,-r2.fun)')
exec(compile(s,'termination-check','exec'))
