if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from boxes import records, CELLS, F
from flint import arb,ctx
import math
P=arb.pi()
def ball(f):return arb(f.numerator)/f.denominator
def pref(a):return (1+a*a)**(arb(3)/2)/(2*P*P*(1-a*a).sqrt())
def down(x):return int((x*10**9).lower().floor().unique_fmpz())
def up(x):return -down(-x)
def build():
    credit=[arb(0) for _ in CELLS]; old=[arb(0) for _ in CELLS]
    used=[0]*len(CELLS);last=[F(8,25)]*len(CELLS)
    with open('jobs.txt') as jobs,open('gain.txt') as res:
        for i,(l,r,x,y,q0,q1,g) in records():
            assert last[i]==x<y
            last[i]=y
            assert list(map(int,next(jobs).split()))==[j for z in (l,r,x,y) for j in (z.numerator,z.denominator)]+[q0,q1]
            row=next(res).split()
            if row[0]=='fail':continue
            u,v,a,b=map(ball,(x,y,l,r))
            d=(1-b*b).sqrt()
            # Exact parsed binary64 predecessor covers a downward-rounded endpoint.
            D=arb(math.nextafter(float(row[0]),-math.inf))
            assert D.is_finite()
            X=(P*(4*u/(b*b)-2*b/d)).lower()
            assert X>35 and 2*v/(d*(1+d))<3 and 2*b/d<3
            if D<=0:continue
            U=(X/2).tanh()
            gain=(U*D-(1-U)*2).lower()
            test=(D-2*(-X).exp()*(D+2)).lower()
            if gain>0:
                used[i]+=1
                credit[i]+=u*(v-u)*g/10**9*gain
            if test>0:old[i]+=u*(v-u)*g/10**9*test
        assert not res.read() and not jobs.read()
    for i,(l,r) in enumerate(CELLS):
        assert last[i]==F(111,50)
        one=down(credit[i]*pref(ball(l)));two=down(old[i]*pref(ball(l)))
        assert 0<=one-two<=1
        print(i,l,r,used[i],one,two)
if __name__=='__main__':build()
