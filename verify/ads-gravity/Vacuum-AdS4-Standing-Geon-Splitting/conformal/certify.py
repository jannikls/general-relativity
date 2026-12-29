if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from transverse import *
from flint import arb
def certify():
    ctx.prec=512
    a,b=[list(map(Q,open(k+'.out').read().split())) for k in 'AB']
    assert a[0]==Q(-407,35840) and a[1]==Q(3,512)
    assert a[6:]==[Q(-14604436416496,84756672000),Q(1476864425925,84756672000)]
    assert b[6:]==[Q(-398922377441872,617019996736)*Q(407,630)**3,Q(40498597854225,617019996736)*Q(407,630)**3]
    assert all(a[i]==b[i]*Q(9,16) for i in [4,5])
    print("Independent calculation in boundary time, AdS radius 1")
    print("Seed RW conformal angular coefficient -s^2 c P2(cos theta) cos(3t).")
    print("All pairs below denote rational part then coefficient of pi^2.")
    print("omega2",a[0],"omega4",a[2:4],"mass2/pi",a[1],"mass4/pi",a[4:6])
    print("uniaxial and biaxial fractional omega at (M/pi)^2",a[6:],b[6:])
    shear=cross()
    lower=[3*(a[j]-b[j]*Q(9,16)) for j in [2,3]]
    bc=[shear*x for x in lower]
    print("cos,sin block b",shear,"c2 0 c4",lower)
    print("lambda^2/epsilon^6 = b*c4",bc)
    print("lambda^2/(M/pi)^3",[x/a[1]**3 for x in bc])
    v=arb(bc[0])+arb.pi()**2*bc[1]
    assert v<0
    print("512-bit Arb b*c4",v)
    print("lambda/epsilon^3 -> +/- i times",(-v).sqrt())
    print("lambda/M^(3/2) -> +/- i times",(-v/(arb.pi()*a[1])**3).sqrt())
    print("Formal fundamental shell only. No full Floquet stability assertion.")
if __name__=='__main__':certify()
