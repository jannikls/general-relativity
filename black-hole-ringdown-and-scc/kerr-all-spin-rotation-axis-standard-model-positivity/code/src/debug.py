if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import charges as c
from charges import *
i=int(sys.argv[1]); S=int(sys.argv[2])
a,b=map(ball,CELLS[i])
def test(*args):
    a,b,x,y,m,ed,v,p,*rest=args
    z=prefix0(*args)
    if x in ():pass
    if float(p[0])>.2 or int(float(x)*1000)%100==0:
        k=max([i for i in range(len(v)) if v[i]>v[0]*.1]+[0])
        print('IR' if ed==Q else 'bulk',round(float(x),3),'->',round(float(z),4),round(float(p[0]),4),'last edge',k,round(float(ed[k]),2))
    return z
prefix0=c.prefix.reduce
c.prefix.reduce=test
u=mesh()
for x,y in zip(u,u[1:]):band(a,b,x,y,S,1)
