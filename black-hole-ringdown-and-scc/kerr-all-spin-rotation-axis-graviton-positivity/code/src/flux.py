# floating-point test of the scaled kernel at finite spin: S analytic at z_+ by collocation in x=1/z-eps/2, S(0) by Abel's identity
import numpy as np, sys
PI=np.pi
def cheb(n):
    k=np.arange(n+1);x=np.cos(PI*k/n);c=np.ones(n+1);c[0]=c[-1]=2;c*=(-1.)**k
    X=np.tile(x,(n+1,1)).T;D=np.outer(c,1/c)/(X-X.T+np.eye(n+1));D-=np.diag(D.sum(1));return D,x
def kernel(eps,t,p,be,rho1=2.6,n=44):
    eps,t,p,be=[np.atleast_1d(np.asarray(v,float)).ravel() for v in np.broadcast_arrays(eps,t,p,be)]
    D0,c=cheb(n);s=(1+c)/2/rho1;e=np.exp(-1j*PI/4);x=s*e;D1=D0*2*rho1/e;D2=D1@D1
    ep,T,Pp,B=[v[:,None] for v in (eps,t,p,be)]
    z=1/(x[None,:]+ep/2);y=z*x;P=T+Pp*z+z*z;P1=Pp+2*z;sg=1.5*P1/P;sg1=1.5*(2/P-(P1/P)**2)
    V=B+z*y*(sg*sg+sg1)-(1-ep*z)*sg
    M=x[None,:,None]*D2[None]+(2*x*z-(2*z*y*sg-(1-ep*z)+1j*P))[:,:,None]*D1[None];ii=np.arange(n+1);M[:,ii,ii]+=z*z*V
    rhs=np.zeros((len(eps),n+1),complex)
    pp=(t+2*p/np.maximum(eps,1e-300)+4/np.maximum(eps,1e-300)**2);Fp=np.where(eps>0,np.sqrt(1+1/np.maximum(pp,1)**2),1.)
    M[:,-1,:]=0;M[:,-1,-1]=1;rhs[:,-1]=Fp          # x=0 (index n): z=z_+
    F=np.linalg.solve(M,rhs[...,None])[...,0];Fx=F@D1.T
    z1=z[:,0];P=P[:,0];S=P**1.5*F[:,0];Sp=P**1.5*(sg[:,0]*F[:,0]-Fx[:,0]/z1**2)
    nu=2-1j*t;f=np.ones(len(eps),complex);fm=0*f;Z=f.copy();Zd=nu*f
    for k in range(1,220):
        ka=nu+k;kb=ka-1
        g=(-(be+1j*p*(kb-1.5)+eps*kb*(3-kb)/2)*f*z1-1j*(ka-2-3)*fm*z1*z1)/(k*(k+2-1j*t));fm,f=f,g;Z=Z+f;Zd=Zd+ka*f
    u=eps*z1/2;L0=sum(u**j/j for j in range(1,60));L1=sum(u**(j-1)/j for j in range(1,60));L2=sum(u**(j-2)/j for j in range(2,60))
    E=np.exp(L0*(1+1j*t)+1j*p*z1*L1+1j*z1*z1*L2)      # w^2 z^{1-it}
    A=E*(S*Zd-z1*Sp*Z)/nu                              # z^{nu} factors cancel: W=z^{nu-1}(S Zd - z S' Z)
    with np.errstate(all='ignore'): th=np.where(abs(t)<1e-9,1/(2*PI),t/(-np.expm1(-2*PI*np.where(t==0,1,t))))
    return abs(A)**2/(1+t*t)-th
