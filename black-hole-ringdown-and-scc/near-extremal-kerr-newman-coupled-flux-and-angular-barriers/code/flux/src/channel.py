if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from loc import *
ctx.threads=1
for d in ['.01','.005','.002']:
    for s in ['1.5','2.1','3.5','4.0']:
        r=solve_all(d,'.95',3,s,4)
        gamma=gam(r,None)[1]/arb(d)**12
        print('m3',d,s,gamma.str(14,radius=False),flush=True)
