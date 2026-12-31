"""Serial radial replay with independent threshold and root-hull checks."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys, hashlib, platform, flint
from pathlib import Path
src=Path('reference.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='970c084a8760d1df1c382c116bc51804ea6ea1ae0b557ce828c98b2c3cd07807'
print(flint.__version__,flush=True)
class Serial:
    def __init__(self,n): assert n==1
    def __enter__(self): return self
    def __exit__(self,*args): return False
    def imap_unordered(self,f,xs): return map(f,xs)
for b in (256,512):
    print('bits',b,flush=True)
    s=src.decode().replace('ctx.prec=64','ctx.prec='+str(b))
    s=s.replace('from multiprocessing import Pool','Pool=Serial')
    s=s.replace('kr=kD.rng()', 'kr=kD.rng(); Xr=Xr.union(T.rng())')
    s=s.replace('k+=1; mn=', 'assert LB[0]*1000000000>2758; record(reg,b,LB[0]); k+=1; mn=')
    assert s.count("assert LB[0]*1000000000>2758")==1 and s.count("Xr=Xr.union(T.rng())")==1
    sys.argv=['reference.py','I,II,IIIa,IIIb','1','21']
    g={'__name__':'__main__','Serial':Serial}
    from collections import Counter
    from fractions import Fraction
    import math
    face=Counter()
    volume=Counter()
    best={}
    def record(reg,box,lb):
        if not box[1][0] or (reg=='II' and not box[0][0]):face[reg]+=1
        volume[reg]+=math.prod(Fraction(str(v-u)) for u,v in box)
        if reg not in best or lb<best[reg]:best[reg]=lb
    g['record']=record
    exec(compile(s,'replay','exec'),g)
    assert all(not t[4] and t[0]+64==2*t[1]+t[2] for t in g['tot'].values())
    assert {r:(t[1],t[2]) for r,t in g["tot"].items()} == {
        "I":(16968,0), "II":(1562,0), "IIIa":(250,0), "IIIb":(240,19)}
    print('PASS all leaves strictly above 27/10^7',flush=True)
    for r in best:print('chart',r,'leaf minimum',best[r].str(18),'D0',face[r],'accepted volume',volume[r])
    print('strict lower bound 2758/10^9')
