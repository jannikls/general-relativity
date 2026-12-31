"""Independent finite-section diagnostics. No interval or continuum claim."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import numpy as np, scipy
from scipy.special import eval_jacobi,roots_legendre
from scipy.optimize import brentq
from functools import lru_cache
import sys
rng=np.random.default_rng(271828)
@lru_cache(None)
def tables(j,L):
    c,w=roots_legendre(2*L+12)
    s=np.sqrt(1-c*c)
    def basis(spin):
        a,b=abs(j+spin),abs(j-spin)
        n=np.arange(L-(a+b)//2+1)[:,None]
        fac=(1-c)**(a/2)*(1+c)**(b/2)
        pol=eval_jacobi(n,a,b,c)
        u=fac*pol
        norm=np.sqrt((u*u)@w)[:,None]
        dp=0.5*(n+a+b+1)*eval_jacobi(np.maximum(n-1,0),a+1,b+1,c)*(n>0)
        du=(((a-b)/2-j+((a+b)/2-1)*c)/s*u-s*fac*dp)/norm
        return u/norm,du
    A,DA=basis(1)
    B,_=basis(2)
    D=(B*w)@DA.T
    ell=np.arange(max(1,abs(j)),L+1)
    assert np.max(np.abs(D.T@D-np.diag((ell-1)*(ell+2))))<1e-7
    return (A*(w*c))@A.T,(B*(w*c))@B.T,(B*(w*s))@A.T,D
def spectrum(a,Q,m,eps,w,L=36):
    D=1-Q*Q;b=2*Q/D;C=1.5/Q;z=a*w*eps
    ca,cb,s,B=tables(eps*m,L)
    cross=B+z*(1+2*Q*Q/D)*s
    mat=np.block([[-C*np.eye(len(ca))-z*b*ca,cross.T],[cross,C*np.eye(len(cb))+z*b*cb]])
    l=np.linalg.eigvalsh(mat)
    return l[np.argsort(abs(l))[:24]]
def params(lo):
    q=rng.uniform(.003,1.0-lo-.002)
    k=np.exp(rng.uniform(np.log(lo),np.log(1-q-.001)))
    a=np.sqrt(1-q-k)
    return a,np.sqrt(q),k
def axis():
    mn=1;convergence=0
    for i in range(300):
        a,Q,k=params(1e-4); b=2*Q/(1-Q*Q)
        w=rng.uniform(-1,1)*min(15,12/(a*b))
        C=1.5/Q;d=np.sqrt(C*C+4)-C
        eps=1-2*(i%2)
        l=spectrum(a,Q,0,eps,w)
        ll=spectrum(a,Q,0,eps,w,52)
        convergence=max(convergence,max(abs(np.sort(l)-np.sort(ll))))
        E=(ll-d/2)**2-(C+d/2)**2-(a*b*w)**2
        mn=min(mn,min(E/(1+ll*ll)))
    print('m=0 cases=300 modes=7200 min scaled excess',mn,'max L36/L52 change',convergence)
    assert mn>-1e-9
def radial(a,Q,m,eps,w,k,lam,step=.04):
    # B=omega^2-V. Work with B-omega^2 to preserve small tails.
    q=Q*Q;D=1-q;b=2*Q/D;C=1.5/Q;d=np.sqrt(C*C+4)-C
    nu=lam[:,None]-d/2
    theta=nu**2-(C+d/2)**2+4*a*m*w*q/D-(a*b*w)**2
    B=1+a*a-a*m/w+2*k
    x0=brentq(lambda x:k*x+B-4/x**2,1e-9,1e12,xtol=1e-14)
    shift=2*k*(x0+2)**2+2
    ell=np.arange(-12, max(14,np.log(x0)+7),step)
    x=np.exp(ell);y=x+2;T=D*x+2
    N=k*x*x+2*B*x+4*(2+a*a-a*m/w+k)+8/x+shift
    assert min(N)>0
    p=(2*D*D*x**3+7*D*x**2+(3-D)**2*x-4*D)/(y*T*T)
    # gamma = d log(ds/dell)/dell. n = d log((xyN)^1/4)/dell.
    dN=(2*k*x*x+2*B*x-8/x)/N
    d2N=(4*k*x*x+2*B*x+8/x)/N-dN*dN
    g=(1-x/y+dN)/2
    dg=(-2*x/y**2+d2N)/2
    n=(1+x/y+dN)/4
    dn=(2*x/y**2+d2N)/4
    J2=x*N/y
    W=-(theta+2+nu*(d-2*Q/T)-d*Q/T+p+shift*w*w)/N-(dn+n*n-g*n)/J2
    diff=(W[:,:-4]-8*W[:,1:-3]+8*W[:,3:-1]-W[:,4:])/(12*step)
    turns=((diff[:,:-1]<0)!=(diff[:,1:]<0)).sum(axis=1)
    unique=(turns==1)&(diff[:,0]<0)&(diff[:,-1]>0)
    idx=np.argmin(W,axis=1).clip(1,len(x)-2)
    rows=np.arange(len(idx))
    low=W[rows,idx-1];mid=W[rows,idx];hi=W[rows,idx+1]
    center=ell[idx]+.5*step*(low-hi)/(low-2*mid+hi)
    Z=np.tanh((ell[None,:]-center[:,None])/2)
    dz=(1-Z*Z)/2;ddz=-Z*dz;dddz=Z*Z*dz-dz*dz
    f=Z*(1+.4*Z);df=(1+.8*Z)*dz
    ddf=.8*dz**2+(1+.8*Z)*ddz
    dddf=2.4*dz*ddz+(1+.8*Z)*dddz
    curv=dddf-3*g*ddf+(2*g*g-dg)*df
    density=f[:,2:-2]*diff*J2[2:-2]-curv[:,2:-2]/2
    worst=density.min(axis=1)
    bad=unique&(worst<=0)
    return ~unique,bad,mid+w*w
def survey():
    num=np.zeros(4,dtype=int);high=np.zeros(4,dtype=int);peak=-np.inf
    exc=[];worst=0;badbar=0
    with open('exceptions.tsv','w') as stream:
        print('index a Q m eps w lambda kind'.replace(' ','\t'),file=stream)
        for i in range(3689):
            a,Q,k=params(.02 if i%4<2 else .0001)
            m=int(rng.integers(1,9))*(1-2*(i%2))
            eps=1-2*((i//2)%2)
            sr=i<1368
            wh=a*m/((1+np.sqrt(k))**2+a*a)
            cap=12*(1-Q*Q)/(2*a*Q)
            if sr:w=np.sign(m)*min(abs(wh),cap)*rng.uniform(.02,.995)
            else:w=-np.sign(m)*min(cap,rng.uniform(.025,8))
            l=spectrum(a,Q,m,eps,w)
            mult,bad,bar=radial(a,Q,m,eps,w,k,l)
            if sr:
                peak=max(peak,max(bar));badbar+=sum(bar>=0)
            v=np.array([24,24*int(sr),sum(mult),sum(bad)])
            num+=v
            if abs(w)>=1:high+=v
            if any(mult|bad):
                l2=spectrum(a,Q,m,eps,w,52)
                mu2,b2,_=radial(a,Q,m,eps,w,k,l2,.015)
                for j in np.flatnonzero(mult|bad):
                    near=np.argmin(abs(l2-l[j]))
                    if not (mu2[near] or b2[near]):continue
                    kind='turns' if mu2[near] else 'density'
                    exc.append((abs(w),abs(m),kind))
                    print(i,a,Q,m,eps,w,l2[near],kind,sep='\t',file=stream)
    print('columns: modes, superradiant, nonunique, nonpositive with unique minimum')
    print('all',num,'|w|>=1',high)
    print('superradiant largest grid minimum',peak,'nonnegative',badbar)
    for t in ['turns','density']:
        z=[pair for pair in exc if pair[2]==t]
        print('refined',t,len(z),'max |w|',max((p[0] for p in z),default=None),'max |m|',max((p[1] for p in z),default=None))
    print('diagnostic only')
print('numpy',np.__version__,'scipy',scipy.__version__,'seed 271828')
axis()
survey()
