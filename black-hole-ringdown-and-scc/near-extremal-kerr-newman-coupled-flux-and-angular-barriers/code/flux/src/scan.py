if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Empirical zeros of the finite quadrature, no use of target positions."""
from math import hypot
from subprocess import check_output
from functools import lru_cache
import os
os.environ.pop('DETAIL',None)
@lru_cache(None)
def run(d,a,L=3,n=8):
    row=check_output(['./qr',str(d),str(a),str(L),str(L-1),str(n),'6','.72','2'],text=True)
    return list(map(float,row.split()[1:]))
print('qr scan: d alpha lambda L mmax nodes tail step count unitarity mean pole equator magic')
for d in [.05,.02,.01,.005,.002,.001]:
    for x in ['L.65','L.69','L.73']:
        print('map',*run(d,x,4 if d>=.01 else 3),flush=True)
for d in [.005,.003,.002,.001,.0005]:
    for x in [.85,.915,.98,1.025,1.07]:
        print('env',*run(d,x),flush=True)
def zero(f,x,y):
    u,v=f(x),f(y)
    for it in range(12):
        if abs(v)<3e-8:return y,v,it
        w=y-v*(y-x)/(v-u)
        x,u,y,v=y,v,w,f(w)
    if not abs(v)<3e-8:raise ArithmeticError(('unconverged secant',y,v))
    return y,v,12
for d in [.0005,.001,.002,.005,.01,.02,.05]:
    for j in [1,0,2]:
        L=3 if d<.02 else 4
        f=lambda a:run(d,a,L,7)[10+j]
        c=[.95,.914,1.00045][j]+10.3*d+45*d*d
        a,val,it=zero(f,c-.012,c+.012)
        print('root',d,['mean','pole','equator'][j],L,a,a/hypot(1,a),val,it,flush=True)
for l,j,lo,hi in [(.69,1,.002,.005),(.73,2,.005,.01),(.73,1,.01,.02)]:
    w,v,it=zero(lambda d:run(d,'L'+str(l),3,8)[10+j],lo,hi)
    print('ray',l,j,w,v,it,'Q',(1-w*w/(1-l*l))**.5,flush=True)
for L in [3,4,5]:
    for d,l in [(.002,'L.69'),(.01,'L.73'),(.005,1.07),(.02,'L.69')]:
        print('high',*run(d,l,L,9),flush=True)
