from radiation import *
if not __debug__:raise RuntimeError('optimization')
def segment(x,h,y,kind):
    n=140
    H=h*33/32
    if kind=='sonic':
        y0,Y=y
        _,m=step(lambda t,a:sonic_rhs(t,a,y0,None),B(0),-H,Y,n,[1,1,2])
        for a,b in zip(y0,m):
            b.p=a-H*b.p.left_shift(1)
            b.e*=abs(H)
    else:
        _,m=step(lambda t,a:(regular if kind=='outer' else rhs)(t,a,None),x,H,y,n,[1,1,8])
    print(x.str(150),h.str(150),max(a.e.upper() for a in m).str(10),sep=';',file=stream)
    for a in m:print(';'.join(v.str(95) for v in a.p.coeffs()),file=stream)
    return [a.p(B(32)/33)+B(0,a.e) for a in m]
z,u,s=[B(v)+B(0,'1e-119') for v in open('fluid/centre.txt')]
with open('.tmp/fl.raw','w') as stream:
    for end in (0,-1,1):
        if not end:
            x=B(0); p=centre(z,u)
        else:
            h=B(end)/32
            p=segment(B(1),h,sonic(s),'sonic')
            x=1+h
        while (x*p[0]<1 if end==1 else x!=B(5)/8):
            h=(min((x-1)/8,B(1)/16) if end==1 else -min((1-x)/8,x-B(5)/8) if end==-1 else
             min(B(5)/8-x,B(1)/32 if x==0 else min(x/4,B(1)/32)))
            p=segment(x,h,p,'outer' if end else 'inner')
            x+=h
        print('fluid endpoint',x.str(12),(x*p[0]).str(55))
    assert x*p[0]>1
