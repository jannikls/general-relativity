"""Read the six printed enclosures. Work with exact rationals even at the last output digit."""
from fractions import Fraction as F
import re

def require(test, detail):
    if not test:
        raise ValueError(detail)

expected={f'{x}.{f}.{q}' for x in 'SNC' for f in 'gvfh' if (x,f)!=('C','f')
          for q in ('z0','zp','log')}
expected.update(f'{m}.{s}' for m in ('G','GV','GV1','GV3','SM')
                for s in ('N.log','S.log','ratio','Planck','observer'))
expected.update('''I.g I.v I.h I.gv line.sphere line.product line.pref line.alternative
ratio.g ratio.v ratio.f ratio.h observer.ring observer.S4 observer.backRing
observer.dipole observer.inclDipole observer.backInclDipole observer.smeared
observer.Boltzmann shell.minusSlope'''.split())
params={256:'256 65 16 54 160 44 45',512:'512 102 24 80 224 64 70'}
def read(name,bits):
    rows={}
    lines=open(f'{name}-{bits}.log').read().splitlines()
    require(len(lines)>2 and lines[0].startswith('host ') and
            lines[1]=='parameters bits P T L H m J '+params[bits] and
            re.fullmatch(r'PASS seconds [0-9]+(?:\.[0-9]+)? maxRSS_native [0-9]+',lines[-1]),
            (name,bits,'header or trailer'))
    print(name,lines[0],lines[1],lines[-1])
    for s in lines:
        if s.startswith('BALL '):
            _,k,ball=s.split(' ',2)
            v,r=map(F,ball.strip('[]').split(' +/- '))
            require(k not in rows and 0<r<F('1e-46'), (name,bits,k,'duplicate or radius'))
            rows[k]=v-r,v+r
    require(rows.keys()==expected, (name,bits,rows.keys()^expected))
    return rows
runs=[read(n,b) for n in ('alpha','beta','gamma') for b in (256,512)]
for k in sorted(runs[0]):
    lo=max(r[k][0] for r in runs)
    hi=min(r[k][1] for r in runs)
    require(lo<=hi,(k,'disjoint'))
    # Stronger than overlap. Every interval agrees on rounding to 42 places.
    common={round(x*10**42) for r in runs for x in r[k]}
    require(len(common)==1,(k,'ambiguous rounding'))
    q=common.pop()
    print('MATCH',k,('-' if q<0 else '')+str(abs(q)//10**42)+'.'+str(abs(q)%10**42).zfill(42))
print('PASS common enclosures',len(runs[0]),'all six runs')
