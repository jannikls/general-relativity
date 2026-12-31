"""Independent nonlinear weak solve on finite log-radius. No imports from wave.py."""
import numpy as np
from scipy.special import roots_legendre,lpmv,gammaln
from scipy.linalg import solve_banded
from numpy.polynomial import chebyshev as cheb

def bell(t):
    x=t-1; z=1/np.maximum((2-t)*t,.0001); y=np.exp(1-z)
    return y,-2*x*z**2*y, y*(4*x*x*z**4-8*x*x*z**3-2*z**2)

def run(m,e,k,N,L):
    h=2/N; a=e*k
    grid=np.concatenate([np.linspace(0,2,N+1),np.linspace(2,8,N//2+1)[1:]])
    Z,W=roots_legendre(L+5); Z=Z[:,None]; S=np.sqrt(1-Z**2)
    nf=2*L+8; phi=np.arange(nf)*2*np.pi/nf
    z,s,p=np.broadcast_arrays(Z,S,phi)
    z,s,p=[v.ravel() for v in (z,s,p)]
    Y=[]; DY=[]; ls=[]
    for l in range(L+1):
        for j in range(0,l+1,m):
            if (l+j)%2: continue
            r=np.sqrt((2*l+1)*(2 if j else 1)*np.exp(gammaln(l-j+1)-gammaln(l+j+1)))
            P=lpmv(j,l,z)*r
            prev=lpmv(j,l-1,z)*r if j<l else 0
            Y.append(P*np.cos(j*p))
            DY.append(np.stack([((l*z*P-(l+j)*prev)/s)*np.cos(j*p),-j*P*np.sin(j*p)/s]))
            ls.append(l)
    w=np.repeat(W/(2*nf),nf)
    Y=np.array(Y); D=np.array(DY).transpose(1,0,2).copy()
    Pr=Y.T*w[:,None]; DP=D.transpose(0,2,1)*w[:,None]
    ls=np.array(ls); lam=ls+.5
    dt=np.diff(grid)[:,None]; xi=np.array([.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)])
    t=(grid[:-1,None]+xi*dt).ravel()[:,None]
    b=2*N; tt=t[:b]
    # conformal tensor from Fourier decomposition of the meridional first-order system
    mu=np.prod([2*r/(2*r+1) for r in range(1,m+1)])/2
    C,SN=s**m*np.cos(m*p),s**m*np.sin(m*p)
    f,g,d2=bell(tt)
    q,r=roots_legendre(96)
    I=lambda t:t/2*(bell(t*(1+q)/2)[0]**2@r)[:,None]
    J=-m*mu*I(np.array([[2.]]))[0,0]/2
    H=f*C; al=1+e*H; l=m*(m+1); u=2*m*(2*m+1)
    dc=m*np.stack([z*C/s,-SN/s])[:,None]
    ds=m*np.stack([z*SN/s,C/s])[:,None]
    G=g*ds/l+e*f*g*(C*ds+SN*dc)/u
    Gt=d2*ds/l+e*(g*g+f*d2)*(C*ds+SN*dc)/u
    ia=1/al**2; iat=-2*e*g*C/al**3
    ave=lambda x:(x@w)[:,None]
    den=ave(s*s*ia)
    spin=(-e*m*mu*I(tt)-ave(s*G[1]*ia))/den
    G[1]+=spin*s
    dsp=(-e*m*mu*f*f-ave(s*(Gt[1]*ia+G[1]*iat)))/den
    Gt[1]+=dsp*s
    F=(al*f*ds+3*e*f*f*SN*dc)/2-ia*Gt-iat*G
    Fhat=np.fft.fft((F[0]+1j*F[1]).reshape(b,len(Z),nf),axis=-1)
    T=np.zeros_like(Fhat)
    for j in range(-L,L+1):
        if j%m: continue
        d=L-max(2,abs(j))
        V=cheb.chebvander(Z[:,0],d)
        der=cheb.chebder(np.eye(d+1),axis=0)
        Vp=V[:,:d]@der if d else 0
        plus,minus=abs(j+2)/2,abs(j-2)/2
        B=(1-Z)**plus*(1+Z)**minus
        A=B*(-S*Vp+(S*(plus/(1-Z)-minus/(1+Z))+(2*Z+j)/S)*V)
        T[:,:,j]=Fhat[:,:,j]@((B*V)@np.linalg.pinv(A)).T
    tn=np.fft.ifft(T,axis=-1).reshape(b,-1)
    K2=1.5*(f*SN)**2+2*(np.sum((G*ia)**2,axis=0)+abs(tn)**2*ia)
    # P1 element matrices, transparent homogeneous Robin data at both ends
    diag=np.zeros((len(grid),len(ls)))
    diag[1:]+=1/dt+dt*lam**2/3;diag[:-1]+=1/dt+dt*lam**2/3
    diag[0]+=lam*np.tanh(-lam*np.log(a));diag[-1]+=lam
    off=-1/dt+dt*lam**2/6
    bg=np.exp(t/2)+a*np.exp(-t/2); bt=(np.exp(t/2)-a*np.exp(-t/2))/2
    y=np.zeros_like(diag)
    Gd=np.array([v.T*w[:,None] for v in D])
    zero=Y[0]
    for it in range(30):
        uq=(y[:-1,None,:]*(1-xi[None,:,None])+y[1:,None,:]*xi[None,:,None]).reshape(len(t),-1)
        dq=np.repeat(np.diff(y,axis=0)/dt,2,axis=0)
        U=uq@Y; v=bg+e*U
        du=dq[:b]@Y
        # Derivative and value loads, exact removal of order-epsilon monopole
        R=np.zeros_like(uq)
        R[:b]=(H/al*(bt[:b]+e*du))@Pr
        R[:b,0]=e*((H/al*(du-H*bt[:b]))@w)
        V=np.empty_like(uq)
        B=al*K2/(8*v[:b]**7)
        V[:b]=(-(1+l)/4*H*v[:b]+e*B)@Pr
        V[:b,0]=e*((-(1+l)/4*H*U[:b]+B)@w)
        for D0,P0 in zip(D,Gd):
            V[:b]-=e*(H*(uq[:b]@D0))@P0
        V[b:]=(e**3*18*J*J*s*s/v[b:]**7/8)@Pr
        loads=np.zeros_like(y)
        for j,u0 in enumerate(xi):
            loads[:-1]+=(dt*(1-u0)*V[j::2]-R[j::2])/2
            loads[1:]+=(dt*u0*V[j::2]+R[j::2])/2
        old=y.copy()
        for j in range(len(ls)):
            ab=np.vstack([np.r_[0,off[:,j]],diag[:,j],np.r_[off[:,j],0]])
            y[:,j]=solve_banded((1,1),ab,loads[:,j])
        step=np.max(abs(y-old))
        if step<5.e-13:break
    z=(y[0]*a**ls/(1+a**(2*ls+1)))@Y
    da=4*k*k*(z*(4+e*z*(6+e*z*(4+e*z)))@w)
    dm=2*np.exp(4)*y[-1,0]/e
    Q=4*(4*k*k+e*da)*e*(4*k*dm+e*dm*dm-da)/J**2
    print(m,e,k,N,L,J,dm,da,Q,step,sep=',',flush=True)

if __name__=='__main__':
    import sys
    print('m,eps,k,N,L,Jscaled,dm,da,Q,last_update')
    for s in sys.argv[1:]:
        m,e,k,N,L=map(float,s.split(','))
        run(int(m),e,k,int(N),int(L))
