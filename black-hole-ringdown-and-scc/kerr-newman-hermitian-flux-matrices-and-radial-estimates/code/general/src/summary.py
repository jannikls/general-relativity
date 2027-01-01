"""Check printed leading-label claims on the all-spectral run."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from flint import arb as R, ctx
from pathlib import Path
from itertools import product
ctx.threads=1
ctx.prec=620
nodes=('linuxA','linuxB','arm')
for base,p in product(nodes,(256,512)):
    root=Path('results')/base
    print(base,p)
    for name in ('flux','interval'):
        table=(root/'validated'/(name+str(p)+'.dat')).read_text().splitlines()[1:]
        n=pos=0
        amp_max=R(0)
        bounds=[R(0)]*6
        for line in table:
            f=line.split()
            assert len(f)==13
            l,amp,*abs_bounds=map(R,f[5:])
            assert (l*int(f[4]))>0
            assert amp>0 if 0<int(f[3])<100 else amp<0
            n+=1
            pos+=int(amp>0)
            bounds=[max(x,y.upper()) for x,y in zip(bounds,abs_bounds,strict=True)]
            amp_max=max(amp_max,(amp.rad()/abs(amp)).upper())
            assert all(x>0 for x in abs_bounds)
            if name=='interval': assert l.rad()<R('1e-66')
        assert (n,pos)==((24,16) if name=='flux' else (48,32))
        limit = '1.236e-49' if p == 256 else ('1.354e-119' if name == 'flux' else '2.452e-70')
        assert max(bounds[:4]) < R(limit)
        assert amp_max < R('2.65e-52')
        print(name,n,pos,"maxima horizon/out/in/det/tail/growth/relative_amp_radius",
            *(x.str(6) for x in bounds+[amp_max]))
print('PASS')
