"""Numerical continuation in the raw flux problem. Standalone module."""
from raw import *
ctx.dps=80
for i in [0,1]:
    f=C(1)/(i+1)
    s,L,x,b=[C(v).mid() for v in ep[i].split()]
    ctx.cap=4
    jet,ls=along(s,L,x,b,f)
    db=C('1e-12').mid()
    jb,lb=along(s,L,x,b,f,0,0,1)
    r=((jb[1]*db/jet[3])**(C(1)/3)).mid()
    steps=12
    def model(k):
        return (-r*(I*(2*arb.pi()*k/(3*steps))).exp()).mid()
    previous=[]
    crossings=[]
    for k in range(3*steps+1):
        disp=(db*(I*(2*arb.pi()*(k%steps)/steps)).exp()).mid()
        if not previous:
            z=model(0)
            previous=[(s+z).mid(),(L+ls[1]*z+ls[2]*z*z+ls[3]*z**3+lb[1]*disp).mid()]
        previous=solve(*previous,x,(b+disp).mid(),f)
        err=abs((previous[0]-s-model(k))/r)
        print('k',k,'departure',fmt(err,6))
        assert err<arb('.001')
        if k%steps==0:crossings.append(previous[0])
    assert abs(crossings[-1]-crossings[0])<arb('1e-38')
    assert all(abs(crossings[j]-crossings[k])>abs(r) for j in range(3) for k in range(j))
    print('f',fmt(f),'closure after three turns',fmt(abs(crossings[-1]-crossings[0])))
