"""Recompute both gravity debits over the new cells, retaining the spin-two corrected rate input."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from credit import records, CELLS, F, ball, pref, up
from spin2 import *
def skipgain(a,b,x,row):
    if row[0]=='fail':return False
    D=arb(math.nextafter(float(row[0]),-math.inf))
    X=lo(P*(4*x/(b*b)-2*b/(1-b*b).sqrt()))
    U=(X/2).tanh()
    return D>0 and U*D-(1-U)*2>0
def run():
    with open("gain.txt") as f:
        rows=[[] for _ in CELLS]
        for i,(_,_,l,r,*_) in records():rows[i].append((l,r,next(f).split()))
        assert not f.read()
    for i,(l,r) in enumerate(CELLS):
        a,b=ball(l),ball(r)
        u=F(1,50)
        task=[]
        while u<F(8,25):
            v=min(u*F(11,10),F(8,25))
            task.append((u,v,['fail']));u=v
        task+=rows[i]
        u=F(111,50)
        while u<30:
            v=min(u*F(6,5),F(30))
            task.append((u,v,['fail']));u=v
        assert task[0][0]==F(1,50) and task[-1][1]==30 and all(x[1]==y[0] for x,y in zip(task,task[1:]))
        L,R=low(a,b,True),low(a,b,False)
        used=0
        for h,k,row in task:
            x,y=ball(h),ball(k)
            skip=skipgain(a,b,x,row)
            if skip:used+=1
            L+=(y-x)*band(a,b,x,y,True,skip)
            R+=(y-x)*band(a,b,x,y,False)
        print(i,l,r,used,up((L+arb("1e-40"))*pref(b)),up((R+arb("1e-40"))*pref(b)),flush=True)
run()
