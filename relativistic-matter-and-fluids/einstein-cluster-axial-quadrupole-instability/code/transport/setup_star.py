"""Generate orbital quadratures on an areal mesh. Binary input is local to each run."""
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from scipy.fft import dct,dst
from star import star,target,lo,hi,K
def energy(n):
    x,w=roots_legendre(320); x=(1+x)/2
    w=w/2*np.exp(-1/(1-x))/(1-x)**2
    b=np.sqrt(w); mass=b@b; b/=np.sqrt(mass)
    H=np.zeros((n,n)); prev=0
    for i in range(n):
        v=x*b
        H[i,i]=b@v
        v-=H[i,i]*b+prev
        if i<n-1:
            r=H[i,i+1]=H[i+1,i]=np.linalg.norm(v)
            prev,b=r*b,v/r
    x,b=np.linalg.eigh(H)
    return x,mass*b[0]**2
def packet(r,carrier):
    t=(r-3.95)/.53
    return np.exp(1-1/np.maximum(1-t*t,1.e-10))*np.cos(carrier*(r-3.95))
def integ(x):
    c=dct(x,type=2,axis=1)
    n=x.shape[1]; j=np.arange(1,n)
    return (dst(np.column_stack([c[:,1:]/j,np.zeros(len(c))]),type=3,axis=1)+c[:,0,None]*np.pi*((np.arange(n)+.5)/n))/(2*n)
def build(sig,N,fn,carrier=14,refine=1,density=3,outer=1):
    dr=1/N
    r=np.r_[(np.arange(8*N)+.5)*dr,8-.5*dr+np.cumsum(np.minimum(dr*1.025**np.arange(1,2700),outer))]
    r=r[r<2400]
    meta=dict(sigma=sig,N=N,carrier=carrier,outer=outer,refine=refine,density=density)
    if sig==0:
        rr=np.clip(r,1,5)
        m=K*(1-1/rr)**2
        d=np.where((r>1)&(r<5),2*K*(r-1)/r**3,0)
        gx,gw=roots_legendre(40); t=5+(gx+1)*(rr[:,None]-5)/2
        mm=K*(1-1/t)**2
        alpha=np.exp((rr-5)/2*np.sum((mm/t/(t-2*mm))*gw,axis=1))*np.sqrt(1-2*m[-1]/5)
        alpha=np.where(r>5,np.sqrt(1-2*m/r),alpha)
        nm=na=0
    else:
        z,m0,mu0,d0,pi0,w0,err,it=star(sig,refine)
        mu=CubicSpline(z,mu0)
        ms=CubicSpline(z,m0)
        m=ms(np.clip(r,.1,8)); d=np.where(r<8,CubicSpline(z,d0)(np.maximum(.1,r)),0)
        alpha=np.where(r<8,np.exp(mu(np.clip(r,.1,8))),np.sqrt(1-2*m/r))
        ell=CubicSpline(z,z*z*w0/(1-w0))
        v=np.linspace(lo,hi,4001)
        logamp=CubicSpline(v,np.log(np.maximum(1e-280,target(v))/v/ell(v,1)))
        rc=3.95223
        prm=np.sqrt((1+ell(rc)/rc**2)*np.expm1(2*sig**2))
        meta.update(adm=m0[-1],iter=it,resid=err,max_d=max(d0),r_support=z[d0>1e-16][[0,-1]].tolist(),
                    r3_95223=[float(ms(rc)),float(np.exp(mu(rc))),float(CubicSpline(z,d0)(rc)),prm])
        ncen=round(N*density*(hi-lo))
        y=lo+(hi-lo)*(np.arange(ncen)+.5)/ncen
        dy=(hi-lo)/ncen
        ne=({16:4,24:5,32:6,48:7,64:8,96:9}.get(N,8))*refine
        nm=round((2+N*sig*5)*refine)+1
        na=max(96,8*(nm+1))
        s,ws=energy(ne)
        Y=np.repeat(y,ne);s=np.tile(s,ncen);ws=np.tile(ws,ncen)
        good=target(Y)>1e-22
        Y,s,ws=Y[good],s[good],ws[good]
        a=ell(Y); L=np.sqrt(a)
        assert np.min(ell(Y,1))>0
        logH=mu(Y)+.5*np.log1p(a/Y**2)+sig**2*s
        H=np.exp(logH)
        vol=2*L*dy*ws*target(Y)/Y
        fH=-vol/sig**2
        fL=vol*H*(logamp(Y,1)*2*L/ell(Y,1)*(1-s)**2+L/(Y*Y+a)/sig**2)
        def roots(x):
            inside=Y; outside=Y*0+x
            for _ in range(50):
                t=(inside+outside)/2
                good=mu(t)+.5*np.log1p(a/t**2)<logH
                inside=np.where(good,t,inside);outside=np.where(good,outside,t)
            return inside
        left,right=roots(.1),roots(8)
        meta.update(orbit_count=len(Y),harmonics=nm,angles=na,energy=ne,min_turn=left.min(),max_turn=right.max())
    with open(fn,'wb') as f:
        np.array([len(r),N,sig,nm,na,0 if sig==0 else len(Y)],dtype='<f8').tofile(f)
        np.column_stack([r,m,alpha,d,packet(r,carrier)]).astype('<f8').tofile(f)
        if sig:
            lam=(np.arange(na)+.5)*np.pi/na
            for j in range(0,len(Y),128):
                idx=slice(j,j+128)
                radius=(right[idx,None]-left[idx,None])/2
                R=left[idx,None]+radius*(1+np.cos(lam))
                A=np.exp(mu(R)); E=H[idx,None]/A
                pr2=(1+a[idx,None]/R**2)*np.expm1(2*(logH[idx,None]-mu(R))-np.log1p(a[idx,None]/R**2))
                assert np.min(pr2)>0
                p=-np.sqrt(pr2); beta=p/E
                time=-radius*np.sin(lam)/beta/A/np.sqrt(1-2*ms(R)/R)
                omega=A*L[idx,None]/E/R**2
                wr=1/time.mean(axis=1)
                om=(time*omega).mean(axis=1)*wr
                phase=integ(time)*wr[:,None]
                psi=integ(time*(omega-om[:,None]))
                weight=time*wr[:,None]/na
                t=2*np.pi/wr
                block=np.stack([R,phase,psi,beta,p*packet(R,carrier),weight],axis=2)
                np.column_stack([wr,om,L[idx],t*fH[idx],t*fL[idx],block.reshape(len(t),-1)]).astype('<f8').tofile(f)
    return meta
if __name__=='__main__':
    import sys
    print(json.dumps(build(float(sys.argv[1]),int(sys.argv[2]),sys.argv[3],*map(int,sys.argv[4:])),indent=2))
