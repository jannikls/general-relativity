"""Remote radiative vacuum experiment. IRG Hertz input, sourced Teukolsky output."""
if not __debug__: raise SystemExit("Use unoptimized Python")
__author__ = "Jannik Schilling"
import os,platform,sys
if platform.system()!="Linux":raise RuntimeError("remote only")
for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[var]="1"
import numpy as np
from scipy.linalg import expm
from scipy.special import eval_jacobi
from scipy.sparse import csr_matrix
from scipy.integrate import cumulative_simpson
from math import factorial
from connection import lift

def harmonics(m,k,u):
    a,b=2-m,2+m
    return np.array([(1-u)**(a/2)*(1+u)**(b/2)*eval_jacobi(i,a,b,u)/
        np.sqrt(32/(2*i+5)*factorial(i+a)*factorial(i+b)/(factorial(i)*factorial(i+4))) for i in range(k)])

# Coupled angular multiplication and radial collocation.
def generator(n,k,m,dt):
    j=np.arange(2,k+3,dtype=float)
    a=np.sqrt((j*j-4)*(j*j-m*m)/(j*j*(4*j*j-1)))
    X=np.diag(2*m/(j*(j+1)))+np.diag(a[1:],1)+np.diag(a[1:],-1)
    Q=(np.eye(k+1)-X@X)[:-1,:-1]
    X=X[:-1,:-1]
    ind=np.arange(n+1)
    y=(1-np.cos(np.pi*ind/n))/2
    w=(-1.)**ind
    w[[0,-1]]*=.5
    R=w[None,:]/w[:,None]/(y[:,None]-y[None,:]+np.eye(n+1))
    R-=np.diag(R.sum(axis=1))
    d=(n+1)*k
    I=np.eye(k)
    def diag(x): return x[:,None,None]*I
    def block(R,B):return (R[:,None,:,None]*B[:,:,None,:]).reshape(d,d)
    a=1-y
    B=a**2*y**2
    C=-2+14*a*a-8*a**3
    J=-2*y*y*a+a*(-2*y*y+6*y+2j*m*a)
    V=2*a*a+(2-2j*m)*a
    K=12*a*a-2j*m-8+(2-8j*m)*a
    inv=-np.linalg.inv(diag((2+4*a)*(-8+4*a))+Q)
    g=block(R@R,inv@diag(B))+block(R,inv@diag(J))+block(np.eye(n+1),
                inv@(diag(V)-np.diag(j[:-1]*(j[:-1]+1)-2)))
    h=block(R,inv@diag(C))+block(np.eye(n+1),inv@(diag(K)+4j*X))
    A=np.block([[np.zeros_like(g),n*np.eye(d)],[g/n,h]])
    return y,w,expm(dt*A),inv,R,X,Q

def interp(x,w,t):
    dist=t[:,None]-x
    rows=w/np.where(dist==0,1,dist)
    same=np.any(dist==0,axis=1)
    rows[same]=(dist[same]==0)
    return rows/rows.sum(axis=1)[:,None]

def stencil(n,y,order,points=11):
    # Local polynomial differentiation/interpolation on a uniform grid.
    ix=np.clip(np.floor(y+0.5).astype(int)-points//2,0,n-points)[:,None]+np.arange(points)
    x=ix-y[:,None]
    A=x[:,None,:]**np.arange(points)[None,:,None]
    b=np.zeros((len(y),points,1))
    b[:,order,0]=factorial(order)
    val=np.linalg.solve(A,b)[:,:,0]
    return csr_matrix((val.ravel(),(np.arange(len(y)).repeat(points),ix.ravel())),shape=(len(y),n))

def angular(n):
    th=np.pi*(np.arange(n)+0.5)/n
    u=np.cos(th)
    i=np.arange(n)[:,None]
    # Fejer quadrature in du. Differentiate odd fields after multiplying by sin(theta).
    w=2/n*(1-2*(np.cos(2*i[1:n//2+1]*th)/(4*i[1:n//2+1]**2-1)).sum(axis=0))
    even=(-np.sin(i*th)*i).T@np.cos(i*th)*2/n
    return u,w,even.T

def bump(x):
    y=np.maximum(1-x*x,1e-10)
    return np.exp(11*(1-1/y))

def reconstruct(phi,y,u,w,ang,dt,dy,k):
    # Arrays have axes (+2,-2), time, radius, polar angle.
    nt,nr=phi.shape[1:3]
    R=stencil(nr,np.arange(nr),1)/dy
    T=stencil(nt,np.arange(nt),1)/dt
    r=1/(1-y[:,None])
    Q=1-u*u
    W=np.sqrt(Q/2)
    z=r-1j*u
    t=z.conj()
    sig=z*t
    delta=(r-1)**2
    P=r**2+1
    ep=(r-1)/4
    ga=mu=-2/(z*z*t)
    ro=-delta/(4*z)
    pi=1j*W/z**2
    be=u/(4*W*t)
    al=pi-be.conj()
    ta=-1j*W/sig
    m=np.array([2,-2])[:,None,None,None]
    def time(f):return np.stack([(T@g.reshape(nt,-1)).reshape(g.shape) for g in f])
    def dr(f):return np.stack([
        (R@g.transpose(1,0,2).reshape(nr,-1)).reshape(nr,nt,-1).transpose(1,0,2) for g in f])/r**2
    def der(i,f,s):
        if np.isscalar(f):return 0
        v=time(f)
        order=m if len(f)==2 else 0
        if i<=1:
            radial=dr(f)-(2+4/r)*v
            return P/2*v+delta/4*radial+0.5j*order*f if i==0 else -2/sig*radial
        a=1 if i==2 else -1
        df=((f*np.sqrt(Q))@ang[0]-u*f)/np.sqrt(Q) if s else f@ang[0]
        return (a*1j*W*v+df/np.sqrt(2)-a*order*f/(2*W))/(t if i==2 else z)
    # Exact background derivatives (beta and alpha are singular in the spin frame).
    dp=-2*pi/z,pi*(u/np.sqrt(Q)-2j*np.sqrt(Q)/z)
    db=-be/t, -1/(4*W*t*np.sqrt(Q))+be*1j*np.sqrt(Q)/t
    dg=ga*(-2/z-1/t),ga*1j*np.sqrt(Q)*(-2/z+1/t)
    grads={'ep':(.25,0),'ga':dg,'mu':dg,'pi':dp,'be':db,
           'al':tuple(x-a.conj() for x,a in zip(dp,db)),
           'ta':(-2*r*ta/sig,ta*(u/np.sqrt(Q)+2*u*np.sqrt(Q)/sig)),
           'ro':(-(r-1)/(2*z)-ro/z,-1j*ro*np.sqrt(Q)/z)}
    def dbg(i,f,name):
        a,b=grads[name]
        return (delta*a/4,-2*a/sig,b/(np.sqrt(2)*t),b/(np.sqrt(2)*z))[i]
    def bar(f):return 0 if np.isscalar(f) else f[::-1].conj()
    # GHZ (25), weights (-4,0). h=S^dag Phi + conjugate.
    Dphi=der(0,phi,0)+(4*ep+3*ro)*phi
    dphi=der(2,phi,0)+(4*be+3*ta)*phi
    nn=-der(2,dphi,1)-(3*be+al.conj()-ta)*dphi
    mm=-der(0,Dphi,0)-(2*ep-ro)*Dphi
    cross=(der(0,dphi,1)+(4*ep-ro+ro.conj())*dphi+
           der(2,Dphi,0)+(3*be-al.conj()-ta-pi.conj())*Dphi)
    p=(nn+bar(nn))/2
    c=-mm/2
    j=cross/2
    b,a=bar(c),bar(j)
    coeff,psi,errors=lift((ep,ga,be,al,ta,ro,pi,mu),(p,j,a,b,c),bar,der,dbg)
    _,_,pi1,ga1,ta1,nu1,be1,si1,mu1,al1,_,la1=coeff
    P0,P1,K,Y,Z=psi
    def norm(f):
        if np.isscalar(f):return 0.
        return np.sqrt(np.sum((abs(f)**2)@w,axis=0))
    def combine(fs):
        return np.sqrt(sum(norm(f)**2 for f in fs))
    res=combine(errors)
    scale=combine(psi)
    del errors
    # m=0 product of actual Fourier coefficients, both orderings.
    def prod(x,y):return (x*y[::-1]).sum(axis=0,keepdims=True)
    def n1(f,s):return prod(p,der(0,f,s))+prod(j,der(2,f,s))+prod(a,der(3,f,s))
    q1=-prod(c,der(2,Y,1))-prod(2*al1+4*pi1,Y)+3*prod(la1,K)
    q2=n1(Y,1)+prod(2*ga1+4*mu1,Y)-prod(b,der(3,Z,0))-prod(4*be1-ta1,Z)-3*prod(nu1,K)
    q3=(n1(la1,0)+prod(mu1+bar(mu1)+3*ga1-bar(ga1),la1)
          -prod(c,der(2,nu1,1))-prod(3*al1+bar(be1)+pi1-bar(ta1),nu1))
    A=4*mu+mu.conj()+3*ga-ga.conj()
    B=3*al+be.conj()+4*pi-ta.conj()
    source=(sig*z**4/8*(der(1,q1,0)+A*q1+der(3,q2,1)+B*q2+3*q3/z**3))[0]
    projected=source@(harmonics(0,k,u)*w).T
    # Independent first-order Bianchi tests.
    eq1=der(0,Z,0)+(4*ep-ro)*Z-der(3,Y,1)-(2*al+4*pi)*Y-3*la1/z**3
    eq2=der(1,Y,1)+(2*ga+4*mu)*Y-der(2,Z,0)-(4*be-ta)*Z+3*nu1/z**3
    first=Z*z**4/16
    radial=dr(first)-time(first)*(2+4/r)
    vals=[norm(si1),norm(P0),norm(first),norm(radial),scale,res,combine([eq1,eq2])]
    # Independent implementations of H[z^7 (Y^2)_0 /24]. Use the
    # radial Bianchi equation and a product rule in the primary extraction.
    correction=z**7/24*prod(Y,Y)
    proj=w*np.sqrt(15)*Q/4
    direct=(4*(dr(correction)-(2+4/r)*time(correction))+Q*time(correction)+(10+4j*u)*correction)[0,:,0]@proj
    Yr=sig/2*((2*ga+4*mu)*Y-der(2,Z,0)-(4*be-ta)*Z+3*nu1/z**3)
    cr=7*correction/z+z**7/12*prod(Y,Yr)
    cv=z**7/12*prod(Y,time(Y))
    charge=(4*cr+Q*cv+(10+4j*u)*correction)[0,:,0]@proj
    return projected,np.column_stack([f[:,0] for f in vals]+[np.sqrt(np.mean(f[:,y<=.68]**2,axis=1)) for f in [scale,res]]+[charge.real,charge.imag,direct.real,direct.imag])

def run(level):
    n,k,rate,rad,na=[(152,6,16,120,28),(176,7,20,150,34),(200,8,24,180,40)][level]
    dt=1/rate
    count=10*rate+1
    samples=count+30
    u,w,*ang=angular(na)
    grid,weights,step,_,_,_,_=generator(n,k,2,dt)
    dim=(n+1)*k
    state=np.zeros(2*dim,complex)
    state[:dim:k]=bump((grid-.52)/.39)/100
    y=np.arange(int(rad*.89)+1)/rad
    M=interp(grid,weights,y)
    original=np.empty((samples,len(y),k),complex)
    for i in range(samples):
        original[i]=M@state[:dim].reshape(n+1,k)
        state=step@state
    del step
    outputs=[]
    # Tile time with enough halos for repeated centered stencils.
    for i in range(0,count,40):
        left=max(0,i-30)
        stop=min(count,i+40)
        right=min(samples,stop+30)
        plus=original[left:right]@harmonics(2,k,u)*(1-y[:,None])
        phi=np.stack([plus,np.zeros_like(plus)])
        force,diag=reconstruct(phi,y,u,w,ang,dt,1/rad,k)
        outputs.append((force[i-left:stop-left].copy(),diag[i-left:stop-left].copy()))
        del force,diag
    force,diag=[np.concatenate(a) for a in zip(*outputs)]
    grid,_,step,inv,R,X,Q=generator(n,k,0,dt)
    # Only taper outside the past light cone of the observed horizon segment.
    idx=grid<.86
    a=np.clip((grid[idx]-.77)/.09,0,1)
    a=a**5*(126-420*a+540*a*a-315*a**3+70*a**4)
    interp2=stencil(len(y),grid[idx]*rad,0).toarray()
    drive=np.zeros((count,n+1,k),complex)
    drive[:,idx]=(interp2@force)*((1-a)/(1-grid[idx]))[:,None]
    injection=-(inv@drive[:,:,:,None])[:,:,:,0]/n
    source=force[:,0,0]
    area=cumulative_simpson(diag[:,0]**2,dx=dt,initial=0)
    integ=cumulative_simpson(source.real,dx=dt,initial=0)+1j*cumulative_simpson(source.imag,dx=dt,initial=0)
    state[:]=0
    print('level,n,top,rate,rad,angles,v,shear,psi0,F1,Fr1,curvH,errorH,bianchiH,curvBulk,errorBulk,Cre,Cim,directre,directim,focus,Sre,Sim,Ire,Iim,Hre,Him,F2,Fr2')
    for i in range(count):
        # Composite Simpson Duhamel rule on consecutive two-step intervals.
        if i>0:
            state[dim:]+=dt/3*(1 if i%2 else 2)*injection[i-1].ravel()
            state=step@state
            state[dim:]+=dt/3*(2 if i%2 else 1)*injection[i].ravel()
        if i%2:continue
        f=state[:dim].reshape(n+1,k)
        ft=state[dim:dim+k]*n
        fr=R[0]@f-f[0]-6*ft
        H=4*fr[0]+Q[0]@ft+10*f[0,0]+4j*X[0]@f[0]
        row=(*diag[i],area[i],source[i].real,source[i].imag,integ[i].real,integ[i].imag,
             H.real,H.imag,np.linalg.norm(f[0]),np.linalg.norm(fr))
        if not np.all(np.isfinite(row)):raise ArithmeticError('nonfinite')
        print(level,n,k+1,rate,rad,na,i/rate,*('%.13e'%x for x in row),sep=',')
if __name__=="__main__":run(int(sys.argv[1]))
