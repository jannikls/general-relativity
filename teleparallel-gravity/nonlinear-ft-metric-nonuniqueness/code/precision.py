"""Complement the main runs by an explicit 128-decimal-digit fold experiment."""
import active as f
from mpmath import mp
with mp.workdps(128):
    print("Working decimal digits", mp.dps)
    f.rule.cache_clear()
    for R in [2,3,4,6,8,12]:
        e,T,E,a=f.fold(R,320)
        pos=f.peak(f.action(e,-1)[0])
        neg=f.peak(f.action(e,1)[0])
        print(R,mp.nstr(pos,12),mp.nstr(neg,12))
        assert pos < mp.mpf('1e-110') and neg > mp.mpf('1e-5')
