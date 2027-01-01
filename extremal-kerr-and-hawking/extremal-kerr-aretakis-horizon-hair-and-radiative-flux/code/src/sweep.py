"""Cauchy evolution table, Gauss nodes in inverse time on each octave."""
import sys, subprocess, platform, math
from decimal import Decimal as D, getcontext
getcontext().prec=40
def nodes(n):
    for i in range(n):
        x=D(str(math.cos(math.pi*(i+0.75)/(n+0.5))))
        for j in range(10):
            a,b=D(1),x
            for k in range(2,n+1): a,b=b,((2*k-1)*x*b-(k-1)*a)/k
            dx=n*(x*b-a)/(x*x-1)
            x-=b/dx
        yield (3+x)/4,1/(2*(1-x*x)*dx**2)
def settings(base,modes,bits,order,p,rule,start,stop):
    if not (base>=16 and modes>=1 and bits>3*order+80 and order>=18 and order%2==0
            and 1<=p<=4 and rule>=2 and 0<=start<stop):
        raise ValueError("invalid sweep settings")

def sample(row,t,z,m):
    v,*data=map(D,row.split())
    if (len(data)!=2*m+2 or not all(a.is_finite() and math.isfinite(float(a)) for a in [v,*data])
            or abs(v*z/t-1)>D("1e-24")):
        raise ValueError("invalid evolution sample")

def validate(f,hdr):
    # Check every cut and quadrature row in order, even those skipped by the flux sum.
    if len(hdr)!=11 or hdr[0]!="#": raise ValueError("trace header")
    args=list(map(int,hdr[3:]))
    settings(*args)
    base,m,_,_,_,rule,start,stop=args
    for k in range(start,stop):
        t=D(800*2**k)
        n=32*math.ceil(base*math.sqrt(float(t)/800)/32)
        for z,w in [(D(1),D(0)),*nodes(rule)]:
            N,T,Z,W,row=f.readline().split(maxsplit=4)
            if (int(N),int(T),D(Z),D(W))!=(n,t,z,w):
                raise ValueError("trace grid or degree")
            sample(row,t,z,m)
    if f.read(): raise ValueError("extra trace rows")
    f.seek(0)
    f.readline()

if __name__=="__main__":
    base,modes,bits,order,p,rule,start,stop=map(int,sys.argv[1:])
    settings(base,modes,bits,order,p,rule,start,stop)
    print("#","trace",*sys.argv,flush=True)
    for k in range(start,stop):
        t=D(800*2**k)
        n=32*math.ceil(base*math.sqrt(float(t)/800)/32)
        grid=[(D(1),D(0))]+list(nodes(rule))
        cmd=["./evolve",str(n),str(modes),str(bits),str(order),str(p)]+[str(t/z) for z,w in grid]
        rows=[s for s in subprocess.check_output(cmd,text=True).splitlines() if not s.startswith("#")]
        if len(rows)!=len(grid): raise ValueError("solver row count")
        for (z,w),row in zip(grid,rows):
            sample(row,t,z,modes)
            print(n,t,z,w,row,flush=True)
