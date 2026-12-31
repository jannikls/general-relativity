"""Independent finite grid diagnostic, shared physics inputs only."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from scipy.special import roots_jacobi,eval_jacobi,roots_legendre,eval_legendre,xlogy
from math import sqrt,pi,exp
lib=ct.CDLL('./radial.so')
gamma=lib.absorption
gamma.argtypes=[ct.c_double]*5
gamma.restype=ct.c_double
N=22
@lru_cache(None)
def basis(h,m):
    # Gauss-Jacobi normalized functions. Integrate X, X^2 and all moments
    # directly in x with the Jacobi weight.
    A,B=abs(m+h),abs(m-h)
    x,w=roots_jacobi(44,A,B)
    P=eval_jacobi(np.arange(N)[:,None],A,B,x)*np.sqrt(w)
    P/=np.linalg.norm(P,axis=1)[:,None]
    return P,(P*x)@P.T,(P*x**2)@P.T,eval_legendre(2*np.arange(17)[:,None],x)
def solve(a,h,l,m,w):
    P,X,X2,L=basis(h,m)
    c=np.array(w)[:,None,None]*a
    j0=max(h,abs(m))
    j=j0+np.arange(N)
    eig,U=np.linalg.eigh(np.diag(j*(j+1)-h*(h+1))+2*h*c*X-c*c*X2)
    k=int(l-j0)
    E=eig[:,k]
    g=np.array([gamma(a,h,m,wi,ei) for wi,ei in zip(w,E)])
    return E,g,(U[:,:,k].dot(P)**2)@L.T
def mid(r):
    return float(r[1:].split()[0])
def check_points():
    err=[]
    for row in open('evidence/darwin.point.512'):
        pars,e,g,*_=row.split('\t')
        a,h,l,m,w=map(float,pars.split())
        E,G,_=solve(a,h,l,m,[w])
        err.append((abs(E[0]-mid(e)),abs(G[0]/mid(g)-1)))
    print('24 point max absolute E and relative Gamma errors',np.max(err,axis=0))
    assert np.max(err)<2e-10
def summation(a,h,cut,order):
    s=sqrt(1-a*a); temp=s/(4*pi*(1+s));om=a/(2*(1+s))
    eta=-1 if h==.5 else 1
    def S(q):
        return eta*xlogy(1+eta*q,1+eta*q)-xlogy(q,q)
    z,b=roots_legendre(order)
    total=np.zeros(17);nodes=0
    for l in np.arange(h,cut+.51):
        for m in np.arange(-l,l+.1):
            t=m*om/temp
            pts=[];wg=[]
            for sign,left,right in [(1,max(0,-t),34),(-1,0,t)]:
                if right<=left: continue
                cuts=[left]+[x for x in (2,5,9,14,20,27,34,44,56,70,90,120,160,250) if left<x<right]+[right]
                for x,y in zip(cuts,cuts[1:]):
                    pts.extend(sign*((x+y)+(y-x)*z)/2)
                    wg.extend(b*(y-x)/2)
            if not pts:continue
            u=np.array(pts)
            w=temp*u+m*om
            E,G,M=solve(a,h,l,m,w)
            assert np.all(w>0) and np.all(G<1+1e-10) and np.all(G*(1 if eta<0 else u)>0)
            n=1/(np.exp(abs(u))-eta)
            # Signed population formula works on both sides.
            emission=G/(np.exp(u)-eta)
            back=n-np.sign(u)*emission
            assert np.min(back)>-1e-13
            back=np.clip(back,0,1 if eta<0 else np.inf)
            total+=(np.asarray(wg)*(S(n)-S(back)))@M
            nodes+=len(w)
    return total*temp*(1 if h==0 else 2)/(2*pi),nodes
def response(a,mu):
    # Enforce the differential equation by collocation at even Chebyshev points.
    from numpy.polynomial import Legendre
    s=sqrt(1-a*a)
    x=np.cos((np.arange(23)+.5)*pi/46)
    L=[Legendre.basis(2*i) for i in range(len(x))]
    B=np.array([p(x) for p in L]).T
    H=np.array([2*x*p.deriv()(x)-(1-x*x)*p.deriv(2)(x) for p in L]).T
    q=s-s*s*(1-s)/(4*(1+s))*(1-x*x)
    rhs=-B[:,:17]@((4*np.arange(17)+1)*mu)/pi
    y=np.linalg.solve(H+q[:,None]*B,rhs)
    return np.array([mu[0],sum(y),sum(p(0)*v for p,v in zip(L,y))])
weights={'scalar':[1,0,0,0],'weyl':[0,1,0,0],'photon':[0,0,1,0],'grav':[0,0,0,1],
         'pg':[0,0,1,1],'light':[0,3,1,1],'full':[4,45,12,1]}
def grid(deck,reference):
    allnodes=0;err=[]
    for line in open(deck):
        tag,spin,mask,L,n=line.split()
        a=float(spin)
        data=np.zeros((4,17));count=0
        for j,h in enumerate([0,.5,1,2]):
            if int(mask)&(1<<j):
                data[j],num=summation(a,h,int(L),int(n))
                count+=num
        allnodes+=count
        for row in open(reference):
            if row.split()[0]!=tag:continue
            f=row.split()[2]
            assert count==int(row.split()[5])
            ans=response(a,weights[f]@data)
            ref=np.array(list(map(mid,row.split('\t')[1:4])))
            dif=max(abs(ans-ref))
            print(tag,spin,f,count,'A0 Dp De',*['%.12g'%v for v in ans],'max_abs_err %.4g'%dif,flush=True)
            assert np.all(ans*ref>0) and dif<3e-9
            err.append(dif)
    print(deck,'nodes rows max_abs_err',allnodes,len(err),max(err))
    return allnodes,len(err)
if __name__=="__main__":
    check_points()
    assert grid('evidence/bands.txt','evidence/darwin.band.512')==(33536,25)
    assert grid('evidence/endpoints.txt','evidence/darwin.end.512')==(51968,36)
    # Exploratory check of the missing isolated Weyl tower. No extrapolation to the continuum.
    for a in [.94,.95,.96,.97,.98,.99]:
        m,n=summation(a,.5,7,10)
        print('single Weyl, L=7.5 g=10, diagnostic',a,n,response(a,m),flush=True)
