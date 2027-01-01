"""Small independent checks on the archived numerical tables."""
if not __debug__: raise SystemExit("run without -O")
from math import exp, log, pi, sqrt, fsum
from bisect import bisect_right
from pathlib import Path
from statistics import NormalDist

def table(name):
    return [list(map(float,r.split())) for r in Path("data/"+name+".txt").read_text().splitlines()]
def interp(t,e,col=1):
    i=bisect_right([r[0] for r in t],e)-1
    a,b=t[i:i+2]
    return a[col]+(e-a[0])*(b[col]-a[col])/(b[0]-a[0])
def trap(a,b,y,z):
    return (b-a)*(y+z)/2

K,I,A=map(table,["KM","IC12","AUG"])
lo,hi=7.2e7,2.6e9
times=[4*pi*86400*d for d in (335,4605,6574.5)]
def counts(e):
    return [t*interp(T,e) for t,T in zip(times,(K,I,A))]
def partition(*tables):
    return sorted({lo,hi}|{r[0] for t in tables for r in t if lo<r[0]<hi})
def pairs(x):return zip(x,x[1:])
def show(label,*xs):print(label,*[format(x,'.8g') for x in xs])
def report(label,w):
    from math import erfc
    show(label,w,w/exp(1),-NormalDist().inv_cdf(w),-NormalDist().inv_cdf(erfc(sqrt(-log(w)))))
knots=partition(K,I,A)
w,e=max((counts(x)[0]/sum(counts(x)),x) for x in knots)
assert e==lo
report("area maximum",w)
E2=[]
for i in range(3):
    def pl(a,b):
        u,v=counts(a)[i],counts(b)[i]
        m=(v-u)/(b-a)
        return 5.8e-8*(m*log(b/a)+(u-m*a)*(1/a-1/b))
    E2.append(fsum(pl(a,b) for a,b in pairs(knots)))
show("counts",*E2)
report("power law",E2[0]/sum(E2))
other=(2.44/log(10))*lo*(2.243/interp(table("IC9lim"),lo)+1.310/interp(table("AUGlim"),lo))
report("proxy at band edge",counts(lo)[0]/(counts(lo)[0]+other))

s=table("input0")
def fold(a,b):
    # Two-point Gauss rule integrates the affine products.
    h=(b-a)/2
    return h*sum(sum(counts(x))*interp(s,x,3) for x in ((a+b)/2-h/sqrt(3),(a+b)/2+h/sqrt(3)))
total=fsum(fold(a,b) for a,b in pairs(partition(K,I,A,s)))
def number(col):return fsum(trap(a,b,interp(s,a,col),interp(s,b,col)) for a,b in pairs(partition(s)))
Y=number(2)/number(1)
track=1e12*interp(s,1e6,3)/total
ratio=track/(1e12*1.44e-18*10**(-2.37))
show("burst",Y,track,ratio)
assert abs(Y-.262802)<1e-6 and abs(ratio-23.8253)<.001
S=4*pi*(1e9/2.176434e-5)**2
x=.93827208816*1e9*8*pi/(1.220890e19*2.176434e-5)
n=1e-20
r=1/(exp(x)+1)
F=x-log((1-n)/n)
show("fermion",F,F*(n-r/S)/((1-r/S)*n),F*(n-r)/S)
show("independent bosons",log(6/7)/8)
v=2.550533574438179
show("hard cap",1/v,1-exp(-1/v))
show("comparison from printed integrals",1.50831379472e43/5.55698598599e42)
