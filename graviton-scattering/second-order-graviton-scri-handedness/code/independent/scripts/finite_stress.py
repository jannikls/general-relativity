"""Finite-frequency probe away from the limit. Deliberately omit the subtraction once."""
from finite import solve,ctx,C,A
from pathlib import Path
import re
T=Path(__file__).resolve().parents[2]
for p in (256,512):
    ctx.prec=p
    for k,c in [(10,2),(11,4)]:
        for exp in [2,4]:
            ref=next(x for x in (T/'logs/cross.log').read_text().splitlines() if x.startswith(f'bits {p} Mw 0.3 c {c} W 1/{10**exp} twist '))
            old=C(*ref.split()[9:11])
            now=solve(k,exp)
            print(p,k,exp,'S',now.str(23),'vs displayed twist',abs(now-old).str(10),flush=True)
            assert abs(now-old)<A('1e-15')
            if p==256 and k==10:
                bad=solve(k,exp,regularize=False)
                print('no horizon primitive, gap',abs(now-bad).str(12))
                assert abs(now-bad)>A('1e-12')
print('PASS 8 comparisons')
