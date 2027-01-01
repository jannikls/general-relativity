"""Grid sensitivity with exact prolate parametrization. Also check the finite part by summing oscillators."""
import continuum as c
import numpy as np
from math import pi,acos
from scipy.optimize import brentq
from functools import lru_cache
def discrete(x,n):
    r,w=c.gl(n)
    h=(1-.999*r).reshape(-1,1)
    v,k=c.gl(128)
    u=1-v**2
    B,J=c.xyz(h,v)
    I=np.sum(k*J*np.sqrt(np.clip((x*x-B)/(x*x*(1-(c.W/c.H)**2)),0,1)),axis=1)
    L=np.sum(k*J,axis=1)
    return w,I,L
c.lines=lru_cache(None)(discrete)
for n in (24,48,96,192):
    samples=np.linspace(.3,4,38)
    def score(q):
        return max((c.residual(q,x,n,False),x) for x in samples)
    q=1e12*brentq(lambda z:score(z*1e12)[0],3.7,6.6)
    print('unsplit nodes',n,'Qpeak',q,'x',score(q)[1])
for t in (0.,.1,.2,.5,.9,1.):
    off=(pi-acos(t))/pi; n=np.arange(-6500,6501)
    k=np.abs(2*n+off)
    def E(s):return 1/s**2-np.dot(k,np.exp(-s*k))+1/24
    extrap=(4*E(.01)-E(.02))/3;closed=-(1-(2*acos(t)/pi)**2)/8
    print('t',t,'regulated',extrap,'prediction',closed,'absolute residual',abs(extrap-closed))
    assert abs(extrap-closed)<1e-8
