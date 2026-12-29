"""Propagate the forced quadrupole by its closed horizon equation."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "angular"))
from stencil import coefficients
import numpy as np
from connection import lift
R=np.longdouble
if np.finfo(R).nmant<63:raise ArithmeticError('extended precision required')
class Jet:
    """Taylor coefficients in r-1 through degree two, at fixed ingoing coordinates."""
    __array_priority__=10000
    def __init__(self,a,b=0,c=0):self.j=(a,b,c)
    @property
    def v(self):return self.j[0]
    def map(self,F):return Jet(*(F(x) for x in self.j))
    def conj(self):return self.map(np.conj)
    def __add__(self,g):
        if not isinstance(g,Jet):g=Jet(g)
        return Jet(*(x+y for x,y in zip(self.j,g.j)))
    __radd__=__add__
    def __neg__(self):return self.map(lambda x:-x)
    def __sub__(self,g):return self+(-g)
    def __rsub__(self,g):return -self+g
    def __mul__(self,g):
        if not isinstance(g,Jet):return self.map(lambda x:x*g)
        a,b,c=self.j;d,e,f=g.j
        return Jet(a*d,a*e+b*d,a*f+b*e+c*d)
    __rmul__=__mul__
    def inv(self):
        a,b,c=self.j
        return Jet(1/a,-b/a**2,(b*b-a*c)/a**3)
    def __truediv__(self,g):return self*g.inv() if isinstance(g,Jet) else self.map(lambda x:x/g)
    def __rtruediv__(self,g):return self.inv()*g
    def __pow__(self,n):return self if n==1 else self*self**(n-1)
def dr(f):return Jet(f.j[1],2*f.j[2],0*f.v)
def harmonic(k,u):
    a=[np.sqrt(R(5)/32)*(1+u)**2]
    def link(j):return (j*j-4)/(j*np.sqrt(R(4*j*j-1)))
    for l in range(2,k+1):
        a.append(((u-R(4)/(l*(l+1)))*a[-1]-link(l)*a[l-3])/link(l+1))
    return np.array(a)
def measure(data,rate,na,stencil_coeff):
    th=np.arccos(-R(1))*(np.arange(na,dtype=R)+R('.5'))/na
    u=np.cos(th)
    i=np.arange(na,dtype=R)[:,None]
    w=2/R(na)*(1-2*(np.cos(2*i[1:na//2+1]*th)/(4*i[1:na//2+1]**2-1)).sum(axis=0))
    ang=((-np.sin(i*th)*i).T@np.cos(i*th)*2/na).T
    def dt(f):
        ans=0*f
        if stencil_coeff is not None:
            for L,c in enumerate(stencil_coeff,1):
                ans[...,L:-L,:]+=c*(f[...,2*L:,:]-f[...,:-2*L,:])
            return ans*rate
        for L,c in enumerate([2100,-600,150,-25,2],1):
            ans[...,L:-L,:]+=c*(f[...,2*L:,:]-f[...,:-2*L,:])
        return ans*rate/2520
    k=data.shape[1]
    # The origin of the corotating phase can be reset on each tile.
    rot=np.exp(1j*np.arange(len(data),dtype=R)/rate)
    a,b,c=(data.transpose(2,0,1)*rot[None,:,None])@harmonic(k,u)
    at=dt(a)-1j*a
    bt=dt(b)-1j*b
    def pair(x):return np.stack([x,0*x])
    phi=Jet(pair(a),pair(b-a-6*at),pair(c/2-2*b+a-6*bt+8*at+18*(dt(at)-1j*at)))
    r=Jet(R(1),R(1))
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
    m=np.array([2,-2])[:,None,None]
    def time(f):return f.map(dt)-(1j*m/2*f if len(f.v)==2 else 0)
    def der(i,f,s):
        if np.isscalar(f):return 0
        order=m if len(f.v)==2 else 0
        if not i:return P/2*f.map(dt)+delta/4*dr(f)+(1-r*r)/4*1j*order*f
        if i==1:return -2/sig*dr(f)
        a=1 if i==2 else -1
        df=f.map(lambda x:((x*np.sqrt(Q))@ang-u*x)/np.sqrt(Q) if s else x@ang)
        return (a*1j*W*time(f)+df/np.sqrt(R(2))-a*order*f/(2*W))/(t if i==2 else z)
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
        return (delta*a/4,-2*a/sig,b/(np.sqrt(R(2))*t),b/(np.sqrt(R(2))*z))[i]
    def bar(f):return 0 if np.isscalar(f) else f.map(lambda x:x[::-1].conj())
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
        return np.sqrt(np.sum((abs(f.v)**2)@w,axis=0))
    def combine(fs):
        return np.sqrt(sum(norm(f)**2 for f in fs))
    res=combine(errors)
    scale=combine(psi)
    del errors
    # m=0 product of actual Fourier coefficients, both orderings.
    def prod(x,y):return (x*y.map(lambda z:z[::-1])).map(lambda z:z.sum(axis=0,keepdims=True))
    def n1(f,s):return prod(p,der(0,f,s))+prod(j,der(2,f,s))+prod(a,der(3,f,s))
    q1=-prod(c,der(2,Y,1))-prod(2*al1+4*pi1,Y)+3*prod(la1,K)
    q2=n1(Y,1)+prod(2*ga1+4*mu1,Y)-prod(b,der(3,Z,0))-prod(4*be1-ta1,Z)-3*prod(nu1,K)
    q3=(n1(la1,0)+prod(mu1+bar(mu1)+3*ga1-bar(ga1),la1)
          -prod(c,der(2,nu1,1))-prod(3*al1+bar(be1)+pi1-bar(ta1),nu1))
    A=4*mu+mu.conj()+3*ga-ga.conj()
    B=3*al+be.conj()+4*pi-ta.conj()
    source=(sig*z**4/8*(der(1,q1,0)+A*q1+der(3,q2,1)+B*q2+3*q3/z**3))
    eq1=der(0,Z,0)+(4*ep-ro)*Z-der(3,Y,1)-(2*al+4*pi)*Y-3*la1/z**3
    eq2=der(1,Y,1)+(2*ga+4*mu)*Y-der(2,Z,0)-(4*be-ta)*Z+3*nu1/z**3
    first=Z*z**4/16
    correction=z**7/24*prod(Y,Y)
    proj=w*np.sqrt(R(15))*Q/4
    def integral(x):return x.v[0]@proj
    direct=integral(4*dr(correction)+Q*time(correction)+(10+4j*u)*correction)
    Yr=sig/2*((2*ga+4*mu)*Y-der(2,Z,0)-(4*be-ta)*Z+3*nu1/z**3)
    cr=7*correction/z+z**7/12*prod(Y,Yr)
    cv=z**7/12*prod(Y,time(Y))
    charge=integral(4*cr+Q*cv+(10+4j*u)*correction)
    # Affine null normal to the anchored v cut, and diagonal spin connection along it.
    s=-1j*W/t
    sb=s.conj()
    push=prod(p+c*s*s+b*sb*sb,der(0,Z,0))+prod(j+2*c*s,der(2,Z,0))+prod(a+2*b*sb,der(3,Z,0))
    conn=ga1+sb*be1+s*al1+c*s*be+b*sb*al
    geom=integral(-sig*z**4/8*(push+4*prod(conn,Z)))
    return np.column_stack([norm(si1),norm(P0),norm(first),scale,res,combine([eq1,eq2]),integral(source),charge,direct,geom])
def run(n,k,rate,T,kind):
    if kind == 'wide':
        pad,tile = 108,320
        weights = [R(w.numerator)/R(w.denominator) for w in coefficients()]
    elif kind == 'narrow':
        pad,tile = 34,160
        weights = None
    else:
        raise ValueError('unknown stencil')
    x=np.loadtxt('jets',dtype=R).reshape(-1,k,3,2)
    x=x[...,0]+1j*x[...,1]
    if len(x) <= T*rate+pad:raise ValueError('insufficient jet history')
    x=np.pad(x,((pad,0),(0,0),(0,0)))
    count=T*rate+1
    na=2*k+20
    arr=np.concatenate([measure(x[i:min(i+tile,count)+2*pad],rate,na,weights)[pad:-pad] for i in range(0,count,tile)])
    src=arr[:,6]
    H=np.zeros_like(src)
    H[2::2]=np.cumsum((src[:-1:2]+4*src[1::2]+src[2::2])/(3*rate))
    print('v,shear,psi0,F1,curv,err,bi,Sre,Sim,Cre,Cim,Dre,Dim,Gre,Gim,Hre,Him')
    for i in range(0,count,2):
        row=[R(i)/rate,*arr[i,:6].real]
        for z in [*arr[i,6:],H[i]]:row.extend([z.real,z.imag])
        if not np.all(np.isfinite(row)):raise ArithmeticError('nonfinite')
        print(','.join('%.16e'%a for a in row))
if __name__=='__main__':run(*map(int,sys.argv[1:5]),sys.argv[5])
