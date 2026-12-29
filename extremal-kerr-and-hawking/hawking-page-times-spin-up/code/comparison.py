"""Offline integration of the eight pinned zero-spin rows."""
import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
from pathlib import Path
import math,bisect
def get(n):
    return (Path(__file__).resolve().parent/'evidence'/n).read_text().splitlines()
def compute(s,g):
    rows=get(f'spin_{s}_fM.txt')
    fits=get(f'spin_{s}_fits_fM.txt')
    x=list(map(float,rows[0].split()[1:]))
    if len(x)!=200 or x[0]!=.01 or x[-1]!=5: raise ValueError('grid')
    for row,fit in zip(rows[1:],fits[1:],strict=True):
        a,*y=map(float,row.split())
        if a!=0: raise ValueError('spin')
        a1,A,B,C,D,E,F,H=map(float,fit.split())
        if a1!=a or A<=-2 or C>=0:raise ValueError((s,a,a1,A,C))
        def curve(t):
            if t<=x[0]:return 10**B*t**A
            if t>=x[-1]:return 10**(C*t+D+E*math.cos(H*t)+F*math.sin(H*t))
            i=bisect.bisect(x,t)
            return y[i-1]+(y[i]-y[i-1])*(t-x[i-1])/(x[i]-x[i-1])
        factor=g/(8*math.pi)
        lo=10**B*x[0]**(A+2)/(A+2)
        mid=sum((v-u)*((2*u+v)*b+(u+2*v)*c)/6 for u,v,b,c in zip(x,x[1:],y,y[1:]))
        # high fit tail estimates by midpoint integration and an analytic envelope
        rate=-C*math.log(10)
        hi=sum((t:=5+(i+.5)/1000)*curve(t) for i in range(50000))/1000
        env=10**(D+math.hypot(E,F)+C*55)*(55+1/rate)/rate
        val=factor*(lo+mid+hi)
        t=math.sqrt(1-a*a)/(4*math.pi*(1+math.sqrt(1-a*a)))
        grid=[2*t*10**(-5+10*i/999) for i in range(1000)]
        native=factor*sum((v-u)*u*curve(u) for u,v in zip(grid,grid[1:]))
        return val,native,factor*env

def compare(full):
    results=[]
    for j,s,g,i in [(0,'0',1,0),(1,'0.5',2,3),(2,'1',2,1),(4,'2',2,2)]:
        val,native,tail=compute(s,g)
        record=next(x.split() for x in get("blackhawk.txt") if x.startswith(f"s {s} a 0.0 "))
        legacy=next(x.split() for x in get("legacy.txt") if f"index {i} a 0.000000 " in x)
        if ('%.10e'%val,'%.10e'%native)!=(record[5],record[7]) or abs(native/float(legacy[-1])-1)>1e-8:
            raise ValueError('legacy data')
        err=max(abs(val/float(end)-1) for end in full[j][0])*100
        if not (0<err<.051 and tail<1e-278):raise ValueError('normalization')
        print('PASS archived comparison',s,'table %.6f left %.6f excess %.5f%%'%(val*1e5,native*1e5,err))
        results.append((val,native,err))
    return results
if __name__=="__main__":
    from verify_all import calculate,records
    compare(calculate(*records())[0])
