"""Reassemble all panels with adverse endpoints and integer nanounits."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from boxes import CELLS,records,F
from loss import *
import sys
def pref(a):return (1+a*a)**(arb(3)/2)/(2*P*P*(1-a*a).sqrt())
def rest(x,y,r):
    n=math.ceil(math.log(float(y/x))/math.log(r))
    q=(y/x)**(arb(1)/n)
    for k in range(n):
        z=y if k+1==n else (x*q).mid()
        assert z>x
        yield x,z
        x=z
def down(x):
    v=int(lo(x*10**9).floor().unique_fmpz())
    assert arb(v)<=lo(x*10**9)
    return v
def up(x):return -down(-x)
def solve(i,fine,task):
    a,b=map(rat,CELLS[i])
    G=arb(0);A=low(a,b,True);B=low(a,b,False)
    n=0
    start=rat(task[0][0][2]);end=rat(task[-1][0][3])
    last=start
    for (_,_,x,y,q0,q1,g),r in task:
        x,y=rat(x),rat(y)
        assert x.overlaps(last) and y>x
        last=y
        D=arb(0) if r[0]=='fail' else arb(float(r[0]))
        assert D.is_finite()
        t=(2*H(x,y)/(1+(1-H(a,b)**2).sqrt())-2*H(a,b))/(1-H(a,b)**2).sqrt()
        X=lo(P*(4*x/(b*b)+t))
        assert X>36 and abs(t)<3
        # cost of finite X from signed-current comparison, s*coth(pi*s)/2 < 2
        v=lo(D-2*(-X).exp()*(D+2)) if D>0 else arb(0)
        if v>0:
            n+=1
            G+=x*(y-x)*arb(g)/10**9*v
        A+=(y-x)*band(a,b,x,y,True,v>0)
        B+=(y-x)*band(a,b,x,y,False)
    for x,y in list(rest(arb(1)/50,start,1.1))+list(rest(end,arb(30),1.2)):
        A+=(y-x)*band(a,b,x,y,True)
        B+=(y-x)*band(a,b,x,y,False)
    L=down(G*pref(a));R=up((A+arb('1e-40'))*pref(b));T=up((B+arb('1e-40'))*pref(b))
    print(i,int(fine),*CELLS[i],L,R,T,L-R-T,n,len(task),flush=True)
def main():
    s={}
    with open('gain.txt') as ff,open('index.txt') as ii,open('jobs.txt') as jj:
        for i,fine,row in records():
            a,b,x,y,q0,q1,g=row
            assert next(ii).split()==list(map(str,[i,int(fine),a,b,x,y,g]))
            assert list(map(int,next(jj).split()))==[a.numerator,a.denominator,b.numerator,b.denominator,x.numerator,x.denominator,y.numerator,y.denominator,q0,q1]
            s.setdefault((i,fine),[]).append((row,next(ff).split()))
        assert not (ff.read() or ii.read() or jj.read())
    assert len(s)==56
    for (i,f),task in s.items():
        if len(sys.argv)==1 or i in list(map(int,sys.argv[1:])):solve(i,f,task)
if __name__=='__main__':main()
