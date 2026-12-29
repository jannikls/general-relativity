"""Re-enclose the sonic strip and reconstruction coefficient on all 20 real panels."""
from flint import arb,ctx
import re
def ball(s):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s)
    a,b,p=map(int,m.groups())
    return arb(a).union(arb(b))/(10**p)
def run(target):
    ctx.prec=200
    ns=100
    inds=[]
    coeff=[]
    thresholds=[]
    for i,line in enumerate((target/'visibility.release').read_text().splitlines()[1:]):
        f=line.split()
        sonic=list(map(ball,f[20:33]))
        for j in range(ns):
            u=(arb(j).union(arb(j+1))/ns-arb(1)/2)
            a=arb(0)
            for x in reversed(sonic[:-1]):a=a*u+x
            a+=arb(0,sonic[-1].abs_upper())
            q=(265+530*i+530*u)/1000000
            g=1+q
            B=3-q+(1+5*q)*a
            disc=B*B-4*(1-q*q)*(2+(1+3*q)*a)
            if not disc>0:raise ValueError('sonic branch')
            n=(B+disc.sqrt())/(2*(1-q*q))
            F=(1+q*a)/g
            h=(1-a)*2*F/g
            L=1-a+n*(1-q)-2*F
            ax=(1-9*q)/(3*g)
            for s in [arb(341)/1000,arb(420)/1000]:
                ind=(1-a)*(1-s)/L
                lead=(1-a)*(1-s)/h
                if not (a<0 and L>0 and h>0 and 1<ind<2 and lead>0 and s>ax):
                    raise ValueError('index or coefficient')
                inds.append(ind)
                coeff.append(lead)
            thresholds.append(1-L/(1-a))
    def bounds(name,arr,lo,hi):
        if not all(x>arb(lo)/1000 and x<arb(hi)/1000 for x in arr):raise ValueError(name)
        print(name,'strictly inside',lo/1000,hi/1000,'observed interval extrema',float(min(x.lower() for x in arr)),float(max(x.upper() for x in arr)))
    bounds('sonic index',inds,1012,1200)
    bounds('absolute leading factor',coeff,289,350)
    bounds('s at unit index',thresholds,426,452)
    print('PASS 2000 real slices, full frequency window, larger sonic root and nonzero density obstruction')
if __name__=='__main__':
    from pathlib import Path
    run(Path(__file__).resolve().parent.parent)
