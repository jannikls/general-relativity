"""Reduce raw horizon traces. All integrals stop at the last octave."""
from math import pi,log,isfinite
from sweep import validate
import sys
H=24816
A=-4*H/15
C=H**2*128/(100800*pi)
def parse(path):
    with open(path) as f:
        hdr=f.readline().split()
        validate(f,hdr)
        m=int(hdr[4])
        rules=int(hdr[8])
        res={}
        for row in f:
            n,t,z,w,v,*data=map(float,row.split())
            phi=data[0]
            I=data[m:2*m]
            R=phi*(v/2)**5/A
            S=I[0]*v**4/(8*A)
            err=max(abs(data[-2]/phi-1),abs(data[-1]/I[0]-1))
            if w==0:
                res[t]=dict(N=int(n),R=R,S=S,e=err,Q=0,count=0,raw=phi)
            else:
                x=res[t]
                x['e']=max(x['e'],err)
                x['Q']+=w*sum(y*y for y in I)/(512*pi)*t/z**2
                x['count']+=1
        if not all(x['count']==rules and all(map(isfinite,x.values())) and x['Q']>0 for x in res.values()):
            raise ValueError("invalid flux or incomplete band")
    integ=0;last=2*max(res)
    for t,x in reversed(list(res.items())):
        integ+=x['Q']
        x['band']=x['Q']/(C*t**-7*(1-2**-7))
        x['partial']=integ*t**7/C
        x['ratio']=x['partial']/(1-(t/last)**7)
        x['meas']=integ/H**2
        x['slope']=log(abs(res[2*t]['raw']/x['raw']),2) if 2*t in res else float('nan')
    return res
def display(fn):
    tab=parse(fn)
    print(fn)
    print("v N field shear Kdiff_max band partial window D_window/H^2 log2_field_slope")
    for t,x in tab.items():
        print(int(t),x['N'],*(f'{x[y]:.10g}' for y in ('R','S','e','band','partial','ratio','meas','slope')))
    # Three dyadic samples annihilate (a log v + b)/v
    for t in list(tab)[-5:-2]:
        print("extrapolated starting",int(t),*(f"{y}={tab[t][y]-4*tab[2*t][y]+4*tab[4*t][y]:.10g}" for y in ('R','band','ratio')))
    return tab
if __name__=="__main__":
    alltab=[display(x) for x in sys.argv[1:]]
    print("max minus min across sweeps")
    for t in sorted(set.intersection(*(set(tab) for tab in alltab))):
        print(int(t),*(f"{y}={max(x[t][y] for x in alltab)-min(x[t][y] for x in alltab):.4g}" for y in ('R','S','band','ratio')))
