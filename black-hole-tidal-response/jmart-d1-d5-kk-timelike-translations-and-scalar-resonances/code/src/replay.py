"""Instrument a hash-checked reference input in memory on a remote host.
The preserved fit parameters allow out-of-sample quadrature checks."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys,hashlib
from pathlib import Path
src=Path('t1_fish.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='4a9fbc35b3a46b3475169150d0920fb2894b180d4ca9a5e8cbf535fd33c010f3'
s=src.decode().replace('ff,x,rm=max(sols,key=lambda t:t[0]); ', '''ff,x,rm=max(sols,key=lambda t:t[0])
        print('PARAMS',det,m1,m2,ff,*x)
        ''')
assert s.count("print('PARAMS'")==1 and s.count('except Exception: continue')==1
exec(compile(s.replace('except Exception: continue','except Exception: raise'),'instrumented','exec'))
