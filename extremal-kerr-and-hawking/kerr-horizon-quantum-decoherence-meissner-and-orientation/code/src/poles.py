"""Probe the two endpoints of the angular helper."""
from pathlib import Path
import math,sys
from flint import arb as A,ctx
bits=int(sys.argv[1])
ctx.prec=bits
ctx.threads=1
def need(test,*args):
    if not test: raise ValueError(args)
def load_source(name):
    code=Path(name,'arb_check.py').read_text()
    prefix,end=code.split("print('host',",1)
    need('def tensors(' in prefix and 'finite()' in end)
    env={}
    exec(compile(prefix,name+'/arb_check.py','exec'),env)
    return env
datasets=[]
for src in ('src',):
    env=load_source(src)
    counts=[]
    for x in (1,-1):
        good=bad=0
        for l in range(1,55):
            # Condon-Shortley P_l^1(x) / sin(theta) = -P_l'(x).
            exact=-A(x**(l+1)*l*(l+1))/2*(A(2*l+1)/(4*A.pi()*l*(l+1))).sqrt()
            _,dy,w=env['angles'](l,1,x,1)
            need(exact.overlaps(dy*x) and not exact.contains(0),l,x)
            if w.overlaps(exact):good+=1
            else:
                need(w.overlaps(-exact),l,x)
                bad+=1
        counts.append((good,bad))
    print('LIMIT',sys.flags.optimize,bits,src,'(matched,opposite) north south',counts)
    need(counts==[(54,0),(54,0)])
    sample=[]
    for a in ('0','0.9','1'):
        north,south=env['tensors'](a,10,38,[(1,1),(-1,1)])
        for p,q in zip(north,south):need(p.overlaps(q),a,p,q)
        sample.extend(south)
    datasets.append(sample)
print('PASS poles and reflection',bits,sys.flags.optimize)
