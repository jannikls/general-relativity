"""Generate plot coordinates in a disposable copy of this folder."""
from math import log10, pi
from cmath import cos, exp
def series(name,z):
    with open(name+'.dat','w') as f:
        for w in z:print('%.9f %.9f'%(w.real,w.imag),file=f)
def pot(y):
    r=1+.02*y
    return y*(1-y)*(r-.215)*(r+2.235)/((1+.215+.215**2+1.02*2.235+.205**2)*(r*r+.205**2))
series('potential',(complex(i/120,pot(i/120)) for i in range(121)))
series('loop',((1-cos(i*pi/120+2.35j))/2 for i in range(241)))
series('spiral',(1/(1+exp(-(1+.9j)*(i/24))) for i in range(-288,289)))
errors=(1.2849096653293766e-7,5.222164222637936e-10,3.5936911490188807e-12,
        7.646956825980069e-14,1.794767464628251e-13,4.035107828985031e-13)
series('errors',(complex(i*2,14+log10(e)) for i,e in enumerate(errors)))
