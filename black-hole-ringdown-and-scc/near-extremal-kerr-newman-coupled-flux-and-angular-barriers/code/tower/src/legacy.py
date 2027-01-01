if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Reproduce the failed evaluation using the legacy loc.py with midpoint resets."""
import loc
from flint import ctx,arb
ctx.threads=1
for bits in (256,320,512):
    ctx.prec=bits
    a=arb('0.6')
    q=arb('0.05')
    w=arb('.5')
    d=(1-a*a-q*q).sqrt()
    for N in (56,72,84,96):
        data=loc.solve_all(d,a/d,2,w/d,3,NT=N)
        print(bits,N,'inner legacy midpoint',loc.gam(data,None)[1].mid().str(14),flush=True)
