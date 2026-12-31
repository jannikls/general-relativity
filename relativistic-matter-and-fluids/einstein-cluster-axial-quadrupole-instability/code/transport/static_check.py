"""Reintegrate the occupied shell at off-grid points. No table of radial pressure kernels."""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from star import star,target,lo,hi
def test(sig,n):
    r,m,mu,d,Pi,w,err,it=star(sig,n)
    ell=CubicSpline(r,r*r*w/(1-w))
    M,V,D,P,W=[CubicSpline(r,v) for v in (m,mu,d,Pi,w)]
    R=np.r_[np.linspace(.67,1.3,61),np.linspace(1.321,5.91,179),3.95223]
    y=np.linspace(lo,hi,max(5201,round(10/sig)))+1.e-6
    a=ell(y)
    assert np.min(ell(y,1))>0
    delta=V(R[:,None])-V(y)+.5*np.log1p(a/R[:,None]**2)-.5*np.log1p(a/y**2)
    I,J=np.nonzero(delta<sig**2)
    X=R[I]; A=a[J]/X**2; rem=1-delta[I,J]/sig**2
    # Radial momentum quadrature independent of the static table.
    pmax=np.sqrt((1+A)*np.expm1(2*rem*sig**2))
    t,weight=roots_legendre(44)
    p2=(pmax[:,None]*t)**2
    e2=1+A[:,None]+p2
    left=np.maximum(1.e-10,rem[:,None]-.5*np.log1p(p2/(1+A[:,None]))/sig**2)
    f=(pmax*target(y[J])*(y[1]-y[0])/sig**2/y[J])[:,None]*weight*np.exp(-1/left)/np.sqrt(e2)
    def integ(v):return np.bincount(I,np.sum(f*v,axis=1),minlength=len(R))
    d2,pi2,pt2=integ(e2),integ(p2),integ(A[:,None])
    v2=A[:,None]/e2
    pz=integ(p2*(v2-(W(X)[:,None]-v2)/(left*sig)**2))
    res=pz+(d2+pi2)*W(R)-pt2
    glob=[max(abs(j)) for j in (d2-D(R),pi2-P(R),res)]
    ann=[max(abs(j[(R>=3)&(R<=4.8)])) for j in (d2-D(R),pi2-P(R),res)]
    print(sig,n,*('%.6e'%q for q in [m[-1],err,*glob,*ann]),flush=True)
if __name__=='__main__':
    print('sigma level mass fixed_res max_d max_Pi max_TOV ann_d ann_Pi ann_TOV')
    for s in [.03,.01,.003,.001]:
        for n in [1,2]: test(s,n)
