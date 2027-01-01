"""Exploratory finite-optical-length scan. No interval claims. No files written."""
from continuum import *
from scipy.optimize import brentq
from scipy.special import roots_legendre
from functools import lru_cache
hc,hs=1.973269804e-16,6.582119569e-25
def entropy(f):
    j=np.arange(20)+.5
    b0=brentq(lambda b:np.sum(4*j*np.exp(-b*j)/(1+np.exp(-b*j)))-f/16,1,100)
    return (np.sum(4*np.log1p(np.exp(-b0*j)))+b0*f/16)/np.log(2)
def row(q,n,kap=1,cut=1,em=1):
    R,C,chi,g=scales(q)
    rho=g*137.035999/(4*pi)
    d0=(4*chi*R*(16*C/(9*q*kap))**2)**(1/3)
    @lru_cache(maxsize=256)
    def data(d):
        w,L,f=weights(q,d*H/np.sqrt(q),n,False,em)
        zmin=max(np.sqrt(4*chi*R/d**3)/kap,np.sqrt(9*q)/(C*cut))*16*C/(9*q)
        def fun(z):return np.dot(w,(3+f)/(1+L*z*9*q/(16*C))**2-3)/9-z
        return fun(zmin),fun
    a=max(d0,1.16*np.sqrt(q)/H)
    if data(a)[0]<=0:
        a=d0*(1.55 if q<1e3 else 1.12)
        if data(a)[0]<=0:return
    def edge(y):return data(np.exp(y))[0]
    dl=np.exp(brentq(edge,np.log(.99*d0),np.log(a)))
    dh=np.exp(brentq(edge,np.log(a),np.log(max(100/ein,10*a))))
    T=(dh**3-dl**3)/(32*chi*rho*R**2)
    def point(d):
        fun=data(d)[1]
        z=brentq(fun,0,1.001,xtol=1.e-19)
        return 16*C/(9*q*z),entropy(z)*9*q
    ell=point(dh)[0];bits=point(dl)[1]
    t,w=gl(36)
    rates=[(lambda L,B:B/(pi*L))(*point((dl**3+s*(dh**3-dl**3))**(1/3))) for s in t]
    total=T*np.dot(w,rates)
    return [q,dl*hc,dh*hc,ell*hc,pi*ell*hs,T*hs,bits,total]
if __name__=='__main__':
    for n in (16,32):
        print('n',n,'Q dlow_m dhigh_m ellhigh_m piell_s life_s bits_at_dlow total_estimate')
        rows=[]
        for q in sorted(set([1e2,1e4,1e6,1e8,1e10,1e11,1e12,5.30e12,5.40e12]+list(np.geomspace(1e8,5.25e12,45))+list(np.linspace(3e12,5.25e12,10)))):
            z=row(q,n)
            if z is None:print(q,'no seed');continue
            print(' '.join(f'{v:.9g}' for v in z),flush=True)
            rows.append(z)
        for k in range(2,8):
            z=max(rows,key=lambda a:a[k])
            print('sample peak column',k,'Q',z[0],'value',z[k],flush=True)
    for K,C,E in [(.3,1,1),(2,1,1),(1,3,1),(1,1/3,1),(1,1,1.38)]:
        rows=[row(q,14,K,C,E) for q in np.geomspace(1e8,7.5e12,23)]
        print('sensitivity',K,C,E,'sample peaks d/ell/life/bits/total',*(max(z[k] for z in rows if z) for k in [2,3,5,6,7]),flush=True)
