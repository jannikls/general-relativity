"""Independent contour calculation. Units G=M=c=1, time dependence exp(-i omega t)."""
from verify import require
import numpy as np
from scipy import linalg as la, special as sp, optimize
from functools import lru_cache
import ctypes as ct
from pathlib import Path
import json,time,sys,resource
lib=ct.CDLL(str(Path(__file__).resolve().with_name('curv.so')))
def call(fn,*args):
    require(all(type(z)==int or (z.dtype==complex and z.flags.c_contiguous) for z in args), 'calculate.py:10')
    fn.restype=None
    fn(*(z if type(z)==int else ct.c_void_p(z.ctypes.data) for z in args))
def buf(z):return np.ascontiguousarray(z,dtype=complex)
def lin(g,inv,h,t=0,p=0):
    out=np.empty(h.shape[:-3]+(4,4),complex)
    call(lib.lin,len(g),h.shape[1] if h.ndim==5 else 1,g,inv,buf(h),buf([t,p]),out)
    return out
class Taylor:
    __array_priority__=100
    def __init__(self,x):
        self.c=x if isinstance(x,dict) else {(0,0):x}
    def __getitem__(self,k):return self.c.get(k,0)
    def __add__(s,x):
        c=s.c.copy()
        for k,v in (x.c if isinstance(x,Taylor) else {(0,0):x}).items(): c[k]=s[k]+v
        return Taylor(c)
    __radd__=__add__
    def __neg__(s):return s*(-1)
    def __sub__(s,x):return s+(-x)
    def __rsub__(s,x):return (-s)+x
    def __mul__(s,x):
        if not isinstance(x,Taylor):return Taylor({k:v*x for k,v in s.c.items()})
        c={}
        for (i,j),u in s.c.items():
            for (p,q),v in x.c.items():
                if i+j+p+q<=4:
                    k=i+p,j+q
                    c[k]=c.get(k,0)+u*v
        return Taylor(c)
    __rmul__=__mul__
    def __pow__(s,n):
        if n==2:return s*s
        y=s[0,0];d=Taylor({k:v/y for k,v in s.c.items() if k!=(0,0)})
        a=b=Taylor(y**n)
        for k in range(1,5):
            b=b*d*((n+1-k)/k);a+=b
        return a
    def __truediv__(s,x):return s*x**(-1)
    def __rtruediv__(s,x):return s**(-1)*x
    def diff(s,d):
        return Taylor({(i-1+d,j-d):(i if d==0 else j)*v for (i,j),v in s.c.items() if (i,j)[d]})
    def jet(s):
        return [s[0,0],s[1,0],s[0,1],2*s[2,0],s[1,1],2*s[0,2]]
def coords(r,x):return Taylor({(0,0):r,(1,0):1}),Taylor({(0,0):x,(0,1):1})
def tensor(n,entries):
    g=np.zeros((n,6,4,4),complex)
    for (i,j),v in entries.items():
        for k,w in enumerate(v.jet()):g[:,k,i,j]=g[:,k,j,i]=w
    return g
def kerr(a,r,x,mass=1.,basis=False):
    R,X=coords(r,x);u=1-X*X;A=R*R+a*a;D=A-2*mass*R;S=A-a*a*u
    make=lambda v:tensor(len(r),v)
    H=make({(0,0):-D/S,(0,3):a*u*D/S,(3,3):-a*a*u*u*D/S})
    P=make({(0,0):a*a*u/S,(0,3):-a*u*A/S,(3,3):A*A*u/S})
    Y=make({(1,1):S/D,(2,2):S/u})
    if basis:
        W=make({(0,0):2*a*u/S,(0,3):-2*mass*R*u/S,(3,3):-2*a*u*u*D/S})
        return np.stack((H,Y,P,W),axis=1)
    return H+Y+P
def angular(a,l,m,w):
    # cos(theta) in orthonormal spin -2 spherical basis
    j=np.arange(max(2,abs(m)),max(2,abs(m))+24,dtype=float)
    b=j[1:]; u=np.sqrt((b*b-4)*(b*b-m*m)/(4*b*b-1))/b
    x=np.diag(2*m/(j*(j+1)))+np.diag(u,1)+np.diag(u,-1)
    c=w*a
    eig,V=la.eig(np.diag(j*(j+1)-2)-4*c*x-c*c*(x@x))
    k=np.argsort(eig.real)[l-int(j[0])]
    return eig[k],V[:,k]
def ratios(a,m,w,A,n):
    # s=-2 Frobenius recurrence in z=(r-r+)/(r-r-)
    b=np.sqrt(1-a*a); d=(2*w-a*m)/b; i=1j
    k=np.arange(n)
    al=(k+1)*(k+3-i*(2*w+d))
    be=-2*k*k+(-2+4*i*((2+b)*w+d*.5))*k+(16+8*b-a*a)*w*w-2*a*m*w+1+2*i*w*(2+b)-A+(4*w+i)*d
    ga=(k-1)*(k-1-6*i*w-i*d)-1-8*w*w+2*i*w-(4*w+i)*d
    f=np.zeros(n,complex)
    for j in range(n-1,0,-1):f[j-1]=-ga[j]/(be[j]+al[j]*f[j])
    return be[0]+al[0]*f[0],f
@lru_cache(256)
def mode(a,l,m):
    if a==0:seed=((l+.5)-1.3/(l+.5)-.5j)/np.sqrt(27)
    else:
        z=round(max(0,a-min(.035,.22*(1-a))),10)
        seed=mode(z,l,m)[0]
    def F(w):return ratios(a,m,w,angular(a,l,m,w)[0],1200)[0]
    w=optimize.newton(F,seed,tol=4e-14,maxiter=45)
    A,v=angular(a,l,m,w)
    f,r=ratios(a,m,w,A,3600)
    require(abs(f)<2e-8 and w.imag<0 and w.imag>-.14, (a,l,m,w,f))
    return w,A,v,np.cumprod(np.r_[1,r]),abs(f)
def profile(P,Q,H,y,z,d):
    # P f''+ Q f'+H f=0, Taylor recursion
    u=Taylor({(0,0):y,(1-d,d):z})
    for j in range(3):
        v=P*u.diff(d).diff(d)+Q*u.diff(d)+H*u
        u.c[(j+2)*(1-d),(j+2)*d]=-v[j*(1-d),j*d]/((j+2)*(j+1)*P[0,0])
    return u
def hertz(a,l,m,md,rad,ang,log):
    w,A,v,c,res=md;b=np.sqrt(1-a*a);rp=1+b
    z=(rad-rp)/(rad-1+b); sig=(w*rp-a*m/2)/b
    d=1+2j*w+1j*sig;e=2-1j*sig
    pref=np.exp(1j*w*(rad-rp)+d*np.log(rad-1+b)+e*log)
    n=np.flatnonzero(abs(c)>max(abs(c))*1e-21)[-1]+2
    val,der=np.polynomial.polynomial.polyval(z,c[:n]),np.polynomial.polynomial.polyval(z,np.polynomial.polynomial.polyder(c[:n]))
    f=pref*val;df=f*(1j*w+d/(rad-1+b)+e/(rad-rp))+pref*der*2*b/(rad-1+b)**2
    al,be=abs(m-2),abs(m+2);y=ang
    p=(1-y)**(al/2)*(1+y)**(be/2);dp=p*(be/(1+y)-al/(1-y))/2
    q=dq=0
    for j,h in enumerate(v):
        h=h/np.sqrt(np.exp(sp.gammaln(j+al+1)+sp.gammaln(j+be+1)-sp.gammaln(j+1)-sp.gammaln(j+al+be+1))/(2*j+al+be+1))
        q+=h*sp.eval_jacobi(j,al,be,y)
        if j:dq+=h*.5*(j+al+be+1)*sp.eval_jacobi(j-1,al+1,be+1,y)
    nr,nx=len(rad),len(y)
    rr=lambda f:np.repeat(f,nx)
    xx=lambda f:np.tile(f,nr)
    r,x=coords(rr(rad),xx(y))
    u=1-x*x; s=u**.5; D=r*r-2*r+a*a; B=r*r+a*a; K=w*B-a*m
    lam=A+(a*w)**2-2*a*m*w
    R=profile(D*D,-2*(r-1)*D,K*K+4j*(r-1)*K-D*(8j*w*r+lam),rr(f),rr(df),0)
    S=profile(u*u,-2*x*u,u*((a*w)**2*x*x+4*a*w*x+A-2)-(m-2*x)**2,xx(q*p),xx(q*dp+dq*p),1)
    psi=R*S
    # Chrzanowski IRG. Use sqrt(2) m_a and scale the reconstructed field by 2.
    Z=r-1j*a*x; T=r+1j*a*x
    L=[-1,Z*T/D,0,a*u]; M=[-1j*a*s/T,0,-Z/s,1j*B*s/T]
    bt=x/(2*s*T); pc=-1j*a*s/(T*T); tau=-1j*a*s/(Z*T)
    dr=lambda h:h.diff(0)-1j*K/D*h
    dx=lambda h:((a*w*s-m/s)*h-s*h.diff(1))/T
    U=dx(psi)+(4*bt+3*tau)*psi; V=dr(psi)-3/Z*psi
    ll=-dx(U)-(2*bt+pc-tau)*U; mm=-dr(V)-V/Z
    lm=(dr(U)+(1/Z-1/T)*U+dx(V)+(4*bt-2*pc-tau)*V)*.5
    return tensor(nr*nx,{(i,j):ll*L[i]*L[j]+mm*M[i]*M[j]+lm*(L[i]*M[j]+M[i]*L[j]) for i in range(4) for j in range(i,4)})
def mesh(a,w,nr,nx,tilt=.87):
    b=np.sqrt(1-a*a);z=np.exp(1j*tilt);h=min(.034,.18*b)
    end=np.sqrt(47/(2*h*(w*z).imag))
    T=np.arcsinh(end*.58); t=(np.arange(nr)+.5)*2*T/nr-T
    s=np.sinh(t)/.58+1j
    r=1+b+z*h*s*s;dr=2*z*h*s*np.cosh(t)/.58*2*T/nr
    x,wx=sp.roots_legendre(nx)
    return r,x,np.log(h)+1j*tilt+2*np.log(s),np.outer(dr,wx).ravel()
def solve(a,l,m,bg=None,nr=128,nx=32,tilt=.87,parameter_stencil=False):
    md=mode(a,l,m);w=md[0]
    rad,ang,log,wt=mesh(a,w,nr,nx,tilt)
    y=hertz(a,l,m,md,rad,ang,log);y/=np.max(abs(y[:,0]))
    r,x=np.repeat(rad,nx),np.tile(ang,nr)
    g=kerr(a,r,x);inv=buf(np.linalg.inv(g[:,0]));S=r*r+(a*x)**2
    sign=np.array([-1,1,1,-1]);test=buf(y*sign[:,None]*sign)
    sx=np.array([1,1,-1,1])
    other=buf(y.reshape(nr,nx,6,4,4)[:,::-1].reshape(y.shape)*sx[:,None]*sx*np.array([1,1,-1,1,-1,1])[:,None,None])
    # independent differentiation of the weak Einstein operator in frequency
    dual=np.einsum('nij,njk,nkl->nil',inv,test[:,0],inv)
    def norm(h):
        de=lin(g,inv,h,-1j*(w+1),1j*m)-lin(g,inv,h,-1j*(w-1),1j*m)
        return -.5*np.einsum('n,nij,nij->',wt*S,dual,de)
    terms=[];err=[]
    for h in (y,other):
        t=np.empty((len(x),25),complex)
        call(lib.both,len(r),g,inv,h,test,buf(np.r_[-1j*w,1j*m,S]),t)
        err.append(float(np.max(t[:,8].real)))
        if not terms:
            p=(r-1j*a*x)**(-3);q=(r+1j*a*x)**(-3)
            print('orientation',np.max(abs(t[:,6]-24*(p*p+q*q))),np.max(abs(t[:,7]+24j*(p*p-q*q))),np.max(abs(t[:,7]-24j*(p*p-q*q))),flush=True) if __name__=='__probe__' else None
        G=t[:,9:].reshape(-1,4,4)*wt[:,None,None]
        # independent calibration via infinitesimal changes of the Kerr parameters
        def par(i):
            if parameter_stencil:
                h0=1.e-4
                def P(k):return kerr(a+(i==0)*k*h0,r,x,1+(i==1)*k*h0)[:,0]
                return np.sum(G*(8*(P(1)-P(-1))-(P(2)-P(-2))))/(12*h0)
            da,dm=1-i,i
            U=1-x*x;D=r*r-2*r+a*a;Y=2*r/S
            dS=2*a*da*x*x;dY=Y*(dm-dS/S)
            return np.sum(G[:,0,0]*dY-2*G[:,0,3]*U*(da*Y+a*dY)
                       +G[:,1,1]*(dS/D-S*(2*a*da-2*r*dm)/D**2)
                       +G[:,2,2]*dS/U+G[:,3,3]*U*(2*a*da+U*(2*a*da*Y+a*a*dY)))
        vals=wt@t[:,1:6]
        if bg:
            vals+=np.einsum('nij,anij->a',G,bg.metric(rad,ang))
        terms.append((norm(h),par(0),par(1),*vals))
    A,B=np.array(terms);plus=-(A[1:]+B[1:])/(A[0]+B[0]);minus=-(A[1:]-B[1:])/(A[0]-B[0])
    da=plus[0];chk=max(abs(da-minus[0]),abs(plus[1]+w+a*da),abs(minus[1]+w+a*da))
    plus=plus[2:];minus=minus[2:]
    if bg:
        shift=bg.dM*(w+2*a*da)-bg.dJ*da
        plus+=shift;minus+=shift
    split=(plus-minus)/2
    coupling_to_odd=plus[[1,4]]*(A[0]+B[0])/(A[0]-B[0])
    for j in [1,4]:
        split[j]=np.sqrt(plus[j]*minus[j])
        plus[j],minus[j]=split[j],-split[j]
    return dict(a=a,l=l,m=m,w=w,plus=plus,minus=minus,half=split,cal=chk,vac=max(err),cf=md[-1],dw=da,nr=nr,nx=nx,odd_response=coupling_to_odd)
def serial(x):
    if isinstance(x,complex):return [x.real,x.imag]
    return x.tolist()
if __name__=='__main__':
    for s in sys.argv[1:]:
        t=time.time();print(solve(float(s),2,2),time.time()-t,flush=True)
