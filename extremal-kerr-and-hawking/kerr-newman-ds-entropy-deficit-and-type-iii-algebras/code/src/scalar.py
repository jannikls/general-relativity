if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
# massless scalar, Kerr M=1, Unruh state: per-mode n_out and generalized-entropy production
import sys,numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
def spheroidal(l,m,c2):
    am=abs(m); N=max(14,l-am+12); L=np.arange(am,am+N)
    A=np.sqrt(np.maximum((L**2-am**2)/(4.*L**2-1),0)); A[0]=0.
    d=np.append(A[1:],np.sqrt(((am+N)**2-am**2)/(4.*(am+N)**2-1)))
    X=np.diag(A**2+d**2)+np.diag(A[1:-1]*A[2:],2)+np.diag(A[1:-1]*A[2:],-2)
    return np.linalg.eigvalsh(np.diag(L*(L+1.))-c2*X)[l-am]
def run(a,lmax,ng,rtol=1e-9):
    b=np.sqrt(1-a*a); rp,rm=1+b,1-b; Om=a/(2*rp); T=b/(4*np.pi*rp)
    xg,wg=leggauss(ng); modes=[]
    for l in range(lmax+1):
        for m in range(-l,l+1):
            segs=[(0,m*Om),(m*Om,m*Om+12*T),(m*Om+12*T,m*Om+40*T)] if m>0 and a>0 else [(0,12*T),(12*T,40*T)]
            for lo,hi in segs:
                for x,w in zip(xg,wg): modes.append((l,m,lo+(hi-lo)*(x+1)/2,w*(hi-lo)/2))
    l,m,w,wt=map(np.array,zip(*modes)); l=l.astype(int);m=m.astype(int)
    lam=np.array([spheroidal(li,mi,(a*wi)**2) for li,mi,wi in zip(l,m,w)])+a*a*w*w-2*a*m*w
    K=lambda r:(r*r+a*a)*w-a*m
    # horizon series f=sum c_n z^n, Delta=z(z+2b), K=K0+2rp w z+w z^2
    K0=K(rp); z0=0.05*2*b if b>0.05 else 0.05*2*b
    c=[np.ones_like(w,dtype=complex)]
    for n in range(0,40):
        cn=c[n]*(n*(n+1)-2j*2*rp*w*n-2j*w*rp-lam)
        if n>=1: cn=cn+c[n-1]*(-2j*w*(n-1)-2j*w)
        c.append(-cn/((n+1)*(2*b*(n+1)-2j*K0)))
    f=sum(cn*z0**n for n,cn in enumerate(c)); g=sum(n*cn*z0**(n-1) for n,cn in enumerate(c) if n)
    zmax=np.maximum(60.,(30+3*lam.clip(0))/w); tau=np.log(zmax/z0); N=len(w)
    def rhs(s,y):
        f,P=y[:N],y[N:]; z=z0*np.exp(tau*s); r=rp+z; D=z*(z+2*b); fp=P/D
        return np.concatenate([fp,2j*K(r)*fp+(2j*r*w+lam)*f])*np.concatenate([tau*z,tau*z])
    y0=np.concatenate([f,z0*(z0+2*b)*g])
    # integrate in chunks for accuracy
    sol=solve_ivp(rhs,(0,1),y0,method='DOP853',rtol=rtol,atol=1e-12)
    if not sol.success or sol.t[-1]!=1 or not np.isfinite(sol.y[:,-1]).all():
        raise RuntimeError(f"incomplete or nonfinite integration: {sol.message}")
    f,P=sol.y[:N,-1],sol.y[N:,-1]; r=rp+zmax; D=(r-rp)*(r-rm)
    # ingoing asymptotic series g=sum b_n r^{-n-1}: (D g')' -2iK g' -(2irw+lam) g=0
    B=[np.ones_like(w,dtype=complex)]
    for n in range(0,24):
        k=n+1
        t=B[n]*(k*(k-1)-lam)                      # r^{-k}: r^2 part + lam
        t=t-2j*(a*a*w-a*m)*0
        if n>=1: t=t+B[n-1]*(-2*(k-1)**2+2j*(a*a*w-a*m)*(k-1))
        if n>=2: t=t+B[n-2]*a*a*(k-2)*(k-1)
        B.append(-t/(2j*w*(k+1)-2j*w))
    G=np.zeros_like(f);Gp=np.zeros_like(f); best=np.full(N,np.inf); alive=np.ones(N,bool)
    for n,bn in enumerate(B):
        t=bn*r**(-n-1.); alive&=(np.abs(t)<=best); best=np.where(alive,np.abs(t),best)
        G=G+np.where(alive,t,0);Gp=Gp+np.where(alive,-(n+1)*t/r,0)
    # R=e^{-i psi}f ; W[R,conj Rin] ; Rin=e^{-i psi}G
    Rp=P-1j*K(r)*f; Rinp=D*Gp-1j*K(r)*G
    W=lambda u,up,v,vp:u*vp-up*v
    # conj(Rin)=e^{+i psi}conj(G): phases cancel in the product
    A=W(f,Rp,np.conj(G),np.conj(Rinp))/W(G,Rinp,np.conj(G),np.conj(Rinp))
    Gam=(K0/w)/np.abs(A)**2
    x=(w-m*Om)/T
    n=Gam/np.expm1(x); s=(n+1)*np.log1p(n)-np.where(n>0,n*np.log(np.maximum(n,1e-300)),0)
    q=wt/(2*np.pi); sr=(x<0)
    out=dict(E=q@(w*n),J=q@(m*n),Sarea=-(q@(x*n)),Srad=q@s,Sgen=q@(s-x*n),low=q@np.log1p(n),
      sr_Sarea=-(q@(sr*x*n)),sr_Srad=q@(sr*s),sr_Sgen=q@(sr*(s-x*n)),minrate=(s-x*n-np.log1p(n)).min(),nmin=n.min(),
      Gmax=Gam.max(),amp=-Gam.min(),lastl=(q*(l==lmax))@(s-x*n),nmodes=N)
    if not all(np.isfinite(v) for v in out.values()):
        raise ArithmeticError("nonfinite scalar diagnostics")
    return out
if __name__=='__main__':
    a=float(sys.argv[1]);lm=int(sys.argv[2]);ng=int(sys.argv[3]);rt=float(sys.argv[4])
    o=run(a,lm,ng,rt); print('a',a,'lmax',lm,'ng',ng,'rtol',rt,' '.join(f'{k}={v:.8g}' for k,v in o.items()))
