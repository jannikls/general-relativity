"""Change only the finite projector and, separately, the six-leg seed."""
import physics as p
from flint import fmpq as Q
a,b,c=p.X
g=p.pairterms(2,2,2,2,a*a,a*a,[p.Poly(),-b*c,b*b],[p.Poly(),-b*c,b*b])
A,B,_,C=g[2]
wave=p.magnetic(2)
r,q=p.logs(2)
f=p.Rad*r*wave.d(3)
z=p.S*q*wave
u=p.maxwell(5,2,-f.d(4+p.h))
v=p.maxwell(5,2,z)
# P -> P+t N, N=D-12P. Complement taken orthogonal to the new P.
for t in [Q(-1),Q(0),Q(1,12),Q(1)]:
    den=A+2*t*(B-12*A)+t*t*(C-24*B+144*A)
    gram=(A*C-B*B)/den
    assert den[0]==A[0] and gram[1]==Q(64,5)
    y=v-t*(u+12*v)
    res=y[2][-1]
    assert res==Q(6,35)
    def action(hom,w):
        return 2*gram*((1-12*t)*z*hom-t*f*hom.d(w))
    ev=action(y,5);ct=res*action(wave,3)
    (ev-ct.shift(2)*(1/p.h)).check(1)
    assert ev[9].v>=1 and ct[7].v>=2
    delta=(ev[9][1]/8-ct[7][2]/6)/4
    p.show(shear=t,linear=ev[9][1],ct2=ct[7][2],delta=delta)
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
    import higher
for seed in (2,3):
    for probe in (2,3):
        with contextlib.redirect_stdout(io.StringIO()):
            ref=higher.run(seed,probe)
            minus=higher.run(seed,probe,-1)
            plus=higher.run(seed,probe,2)
        assert ref[:4]==minus[:4]==plus[:4]
        assert minus[4]==ref[4]-2*ref[2] and plus[4]==ref[4]+4*ref[2]
        p.show(probes=[seed,probe],H2=ref[2],H4=ref[4],minus=minus[4],plus=plus[4])
