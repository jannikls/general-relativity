"""Exploration only. Compactified collocation with a direct ADM readout."""
import os
for v in ['OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
import numpy as np
from scipy.special import lpmv
from math import factorial as fac
from scipy.optimize import minimize
np.seterr(all='raise',under='ignore',over='ignore',invalid='ignore',divide='ignore')
def harm(l,m,z):
    return (-1)**m*lpmv(m,l,z)*np.sqrt((2*l+1)*(2 if m else 1)*fac(l-m)/fac(l+m))
def gradient(l,m,z,p):
    d=1-z*z;b=np.sqrt(d); y=harm(l,m,z)
    a=0 if l==m else np.sqrt((l*l-m*m)*(2*l+1)/(2*l-1))*harm(l-1,m,z)
    t=(l*z*y-a)/b; c=np.cos(p);s=np.sin(p)
    ht=(-z*t/b+(m*m/d-l*(l+1)/2)*y)*c
    hx=-(m/b)*(t-z*y/b)*s
    return t*c,-m*y*s/b,2*(ht**2+hx**2)
def grid(l,m,L,K):
    n=2*L+5; q=2*K+7 if m else 1
    z,w=np.polynomial.legendre.leggauss(n);w=np.repeat(w/(2*q),q);z=np.repeat(z,q)
    p=np.tile((np.arange(q)+.5)*np.pi/q,n) if m else np.zeros_like(z)
    modes=[(j,k) for k in range(K+1 if m else 1) for j in range(k*m,L+1) if not m or (j+k*m+k*(l+1))%2==0]
    B=np.array([harm(j,k*m,z)*np.cos(k*p) for j,k in modes]).T
    return z,w,p,B,np.array([j for j,k in modes])
def run(J,l,m,a,N=56,L=14,K=5,where=None):
    z,w,p,Y,deg=grid(l,m,L,K); yy=Y.T
    angle=np.pi*(np.arange(N)+.5)/(2*N);s=np.cos(angle); d=1-s*s
    x=np.log((1+s)/(1-s)); ind=2*np.arange(N)
    T=np.cos(angle[:,None]*ind);Tp=np.sin(angle[:,None]*ind)*ind/np.sqrt(d[:,None])
    v=d[:,None]**2*T
    dvd=d[:,None]**2*Tp-4*(s*d)[:,None]*T
    op=(8*s[:,None]**2-4*d[:,None]-d[:,None]*ind**2)*T-7*(s*d)[:,None]*Tp
    v0=np.column_stack([d,v[:,:-1]]);op0=np.column_stack([-2*np.ones(N),op[:,:-1]])
    dv0=np.column_stack([-2*s,dvd[:,:-1]])
    if where:
        x0,b=where
        X=x[:,None]-np.array([x0,-x0])
        f0=a*np.exp(-(X/b)**2)
        f=f0.sum(axis=1)[:,None];df=(f0*(-2*X/b**2)).sum(axis=1)[:,None]
    else:f=a;df=0
    gt,gp,tf=gradient(l,m,z,p)
    S=2*((3*np.sqrt(1-z*z)+f*gt)**2+(f*gp)**2)+4*tf*(df/(l*(l+1)-2))**2
    src=J**2*d[:,None]**2/32*S
    pot=src@w
    F=(1+pot)**.125
    U=F[:,None]*np.ones_like(w)
    rows=[np.where(deg==j)[0] for j in range(L+1)]
    for it in range(120):
        P=7*(src*U**-8)@w
        rhs=((-src*U**-7-P[:,None]*(U-1))*w)@Y
        c=np.zeros_like(rhs)
        for j,k in enumerate(rows):
            if k.size:c[:,k]=np.linalg.solve(op0-P[:,None]*v0 if not j else op-4*j*(j+1)*T-P[:,None]*v,rhs[:,k])
        modes=v@c;modes[:,0]=v0@c[:,0]
        u=1+modes@yy
        err=np.max(abs(u/U-1)); U=u
        if err<2.e-12:break
    assert np.isfinite(U).all() and U.min()>.9 and err<1.e-9,(J,l,m,a,err)
    us=dvd@c;us[:,0]=dv0@c[:,0]
    slope=np.min(U+(d/s)[:,None]*(us@yy))
    row=(-1.)**np.arange(N);modes=row@c;modes[0]=c[0,0]+row[:-1]@c[1:,0]
    R2=4*w@((1+Y@modes)**4);M=1+4*c[0,0]
    ratio=M/np.sqrt(R2/4+J**2/R2)
    if where:
        f=2*a*np.exp(-(x0/b)**2)
        S0=2*J**2*((3*np.sqrt(1-z*z)+f*gt)**2+(f*gp)**2)
        throat=np.sqrt(2)*(1+Y@modes)
        Mhor=4*np.dot(deg*(deg+1),modes*modes)+.5*w@(throat**2)+w@(S0*throat**-6)/12
        return ratio,slope,ratio*Mhor/M
    return ratio,slope
def local():
    for l,m,a,x,b in [(2,2,.5,.74,.9),(2,2,.45,.8,1.1),(3,0,.310,.776,1.108)]:
        for n,L,K in [(58,14,6),(90,22,10)]:
            print('local',l,m,a,x,b,n,L,K,*run(100,l,m,a,n,L,K,(x,b)),flush=True)
def scan():
    for J,N in [(1,32),(10,40),(100,54),(10000,96)]:
        r0=run(J,2,2,0,N)[0]
        for l,m in [(2,2),(2,1),(3,1),(3,2),(3,3),(4,2),(4,4)]:
            for a in [.1,1.]:
                R,v=run(J,l,m,a,N,16,6)
                print('wave',J,l,m,a,r0,R,v,R>r0,flush=True)
def limit(l,m,L,K):
    z,w,p,Y,deg=grid(l,m,L,K)
    t=3*np.sqrt(1-z*z)
    def evalsource(g,h):
        S=(t+g)**2+h*h
        U=np.ones_like(z)*1.24
        for i in range(80):
            pot=1.75*w@(S*U**-8)
            c=((S*U**-7/4+pot*U)*w)@Y/(deg*(deg+1)+.25+pot)
            f=Y@c
            if np.max(abs(f-U))<1.e-13:break
            U=f
        assert i<79
        R2=w@(f**4)
        return (2./3)*(w@(S*f**-6))/np.sqrt(R2/4+1/R2)
    return z,p,evalsource
def variations():
    for l,m in [(2,1),(2,2),(3,1),(3,2),(3,3),(4,1),(4,2),(4,3),(4,4),(5,5)]:
        z,p,ev=limit(l,m,18,6);g,h,_=gradient(l,m,z,p)
        d=.001;rp=ev(d*g,d*h);rm=ev(-d*g,-d*h)
        print('variation',l,m,(rp-rm)/(2*d),(rp+rm-2*ev(0,0))/d**2)
    z,p,ev=limit(3,0,28,0)
    B=np.array([gradient(l,0,z,p)[0] for l in [3,5,7]])
    ans=minimize(lambda x:ev(x@B,0),np.zeros(3),method='BFGS',tol=1.e-10)
    print('axisymmetric optimum',ans.fun,ans.x)
def random():
    rng=np.random.default_rng(251206918)
    results=[]
    for l,m in [(2,2),(3,1),(3,2),(4,2)]:
        z,p,ev=limit(l,m,15,5)
        g,h,_=gradient(l,m,z,p)
        for i in range(100):
            a,c=rng.uniform(-.25,.25,2)
            v=ev(a*g+c*gradient(3,0,z,0)[0],a*h)
            results.append((v,l,m,a,c))
    print('random 400',min(results))
if __name__=='__main__':local();scan();variations();random()
