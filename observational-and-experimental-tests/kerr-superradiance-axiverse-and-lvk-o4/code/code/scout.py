import ctypes as ct
from math import sqrt, factorial as fac, log, prod
import csv, sys, os
from pathlib import Path
C=ct.c_double
f=ct.CDLL(str(Path(__file__).with_name('locator.so').resolve())).locate
f.argtypes=[C,ct.c_int,C,ct.POINTER(C)];f.restype=None
def solve(a,m,u,x):
    r=(C*5)(x.real,x.imag)
    f(a,m,u,r)
    v=complex(*r[:2])
    if not (abs(x-v)<.18 and r[4]<1e-6 and 0<r[2]<u):
        raise ValueError((a,m,u,x,list(r)))
    return v,complex(*r[2:4])
def nra(a,m,u):
    n=m+1
    d=a*m-2*(1+sqrt(1-a*a))*u
    c=2**(4*m+2)*fac(n+m)/n**(2*m+4)*(fac(m)/fac(2*m)/fac(2*m+1))**2
    return c*d*u**(4*m+5)*prod(j*j*(1-a*a)+d*d for j in range(1,m+1))
def path(a,m):
    oh=a/(2*(1+sqrt(1-a*a)))
    y=x=m+1.
    out=[]
    for i in range(1,151):
        u=m*oh*i/120
        if u<min(.05*m,.45*oh*m):continue
        z,w=solve(a,m,u,x+x-y)
        y,x=x,z
        out.append((u,x,w))
        if w.real>m*oh:break
    return out
if __name__=='__main__' and len(sys.argv)==1:
    for a in [.9985,.92,.84,.97,.90,.60,.381,.14]:
        for m in range(1,5):
            try:
                p=path(a,m)
                print(a,m,'end',tuple(round(t,6) for t in (p[-1][0],p[-1][1].real)),max(z[2].imag for z in p))
            except Exception as e: print('ERR',e)
def scan(d,m):
    a,M,t,delta=map(float,(d['a'],d['M'],d['years'],d['delta']))
    need=log(8.35e75*M*M*delta/m)*4.925490947e-6*M/(2*31557600*t)
    oh=a/(2*(1+sqrt(1-a*a)))
    p=path(a,m)
    from scipy.interpolate import CubicSpline
    spline=CubicSpline([t[0] for t in p],[t[1] for t in p])
    def val(u):
        z,w=solve(a,m,u,complex(spline(u)) if u>=p[0][0] else m+1)
        return w.imag
    from scipy.optimize import brentq, minimize_scalar
    def edges(fun,end):
        peak=minimize_scalar(lambda u:-fun(u),bounds=(min(end*.3,.1),end),method='bounded',options={'xatol':1.e-7})
        top=peak.x
        e=lambda u:fun(u)-need
        if e(top)<0:return (None,None,top,fun(top))
        if e(min(top*.15,.014*m))>=0:print("endpoint",d,m,e(min(top*.15,.014*m)),flush=True)
        return (brentq(e,min(top*.15,.014*m),top,xtol=1.e-8),brentq(e,top,end,xtol=1.e-8),top,fun(top))
    ex=edges(val,p[-1][0])
    nr=edges(lambda u:nra(a,m,u),m*oh)
    pts={}
    if ex[0]:
        for edge,u in enumerate(ex[:2]):
            # 0.2 percent on low side, finer high-side brackets
            frac=.002 if edge==0 else .0002
            for sign in (-1,1):
                pts[['low_out','high_in','low_in','high_out'][edge+int(sign==1)*2]]=u*(1+sign*frac)
    pts['peak']=ex[2]
    samples=[]
    for label,u in pts.items():
        z,w=solve(a,m,u,complex(spline(u)) if u>=p[0][0] else m+1)
        samples.append([d['id'],m,label,'%.12g'%u,'%.16g'%z.real,'%.16g'%z.imag])
    return ([d['id'],m,need,*ex,*nr],samples)
if __name__=='__main__' and len(sys.argv)>1:
    import multiprocessing as mp
    with open('edges.csv','w') as fe,open('seeds.csv','w') as fs:
        E=csv.writer(fe);S=csv.writer(fs)
        E.writerow('id m threshold cf_low cf_high cf_peak_alpha cf_peak_wI det_low det_high det_peak_alpha det_peak_wI'.split())
        S.writerow('id m label alpha nuR nuI'.split())
        with mp.get_context('fork').Pool(4) as pool:
            for e,ss in pool.starmap(scan,[(d,m) for d in csv.DictReader(open('cases.csv')) for m in range(1,5)]):
                E.writerow(e);S.writerows(ss);print(*e,flush=True)
