"""Finite Gauss sums for one partial wave per spin, no continuum tail claim."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
from modes import A,ctx,rp,a,mode,scale
for p in (1,2):
    for N in (12,24):
        sr=p*a/(2*rp)
        for tag,l,h in [('amp',A(0),sr),('abs',sr,sr+A(9)/100)]:
            v=[A(0)]*4
            for j in range(N):
                z,wt=A.legendre_p_root(N,j,weight=True)
                w=l+(h-l)*(1+z)/2
                d=mode(p,100*w)
                for k in range(4):
                    v[k]+=d[k]*wt*(h-l)/(4*A.pi())
            assert v[2]>v[3] and v[3]>0
            print('SUM',p,N,tag,'area,rad,gen,lower',*(x.str(20) for x in v),flush=True)
print('PASS Gauss',ctx.prec,scale)
