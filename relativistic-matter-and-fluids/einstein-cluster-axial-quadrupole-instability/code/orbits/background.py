"""Static Einstein-Vlasov solve. All radial derivatives in this code are in areal r."""
import numpy as np
from scipy.integrate import cumulative_simpson as cumulative
from scipy.interpolate import CubicSpline
from scipy.special import exp1, roots_legendre
import sys
K=1331/1536
lo,hi=1.03,5.
def taper(x):
    y=np.clip(x,1e-10,1-1e-10)
    return 1/(1+np.exp(np.clip(1/y-1/(1-y),-700,700)))*(x>0)
def target(r):
    u=K*(r-1)**2/r**3
    d=2*K*(r-1)/r**3
    return d*taper((r-lo)/.06)*taper((hi-r)/.08)*np.sqrt(d+u*(1-6*u))/(1-2*u)*(1-3*u)/(1-2*u)/(2*np.pi*(np.exp(-1)-exp1(1)))
def kernel(sig):
    D=np.linspace(0,1,4097)[:,None]
    x,w=roots_legendre(64)
    t=np.sqrt(np.expm1(2*sig**2*(1-D)))
    p=t*x
    v=1-D-.5*np.log1p(p*p)/sig**2
    g=t*np.exp(-1/np.maximum(v,1e-50))*w/sig**2
    return [CubicSpline(D[:,0],np.sum(z*g,axis=1)) for z in [np.sqrt(1+p*p),p*p/np.sqrt(1+p*p)]]
def star(sig,n=1,verbose=False):
    # y represents the areal, rather than logarithmic, center.
    h=1/(int(np.ceil(max(400,.8/sig)/100))*100*n)
    r=np.linspace(.1,8,1+round(7.9/h))
    i0,i1=round((lo-.1)/h),round((hi-.1)/h)
    y=r[i0:i1]
    m=K*(1-1/np.clip(r,1,5))**2
    w=m/(r-2*m)
    scale=target(y)*h/y
    ke,kp=kernel(sig)
    for it in range(160):
        mu=cumulative(w/r,x=r,initial=0)
        a=(r*r*w/(1-w))[i0:i1]
        vm=mu[i0:i1]+.5*np.log1p(a/y**2)
        def D(i,k):
            return (mu[i]+.5*np.log1p(a[k]/r[i]**2)-vm[k])/sig**2
        # Find compact support on each center by doubling and bisection.
        I=np.arange(len(y))
        bounds=[]
        for end in [0,len(r)-1]:
            pin=I+i0; pout=pin*0+end
            for _ in range(len(r).bit_length()):
                mid=(pin+pout)//2; inside=D(mid,I)<1
                pin=np.where(inside,mid,pin); pout=np.where(inside,pout,mid)
            bounds.append(pin)
        left,right=bounds
        size=right+1-left
        k=np.repeat(I,size)
        i=np.arange(len(k))+np.repeat(left+size-np.cumsum(size),size)
        v=np.clip(D(i,k),0,1)
        f=scale[k]*(1+a[k]/r[i]**2)
        d=np.bincount(i,f*ke(v),minlength=len(r))
        Pi=np.bincount(i,f*kp(v),minlength=len(r))
        m=cumulative(d,x=r,initial=0)
        W=(m+r*Pi)/(r-2*m)
        err=np.max(abs(W-w))
        if verbose and (it%5==0 or err<1e-12):
            print(sig,it,err,m[-1],w[i0],w.max(),d.max(),r[left.min()],r[right.max()],len(i),flush=True)
        if err<max(2e-13,1e-17/sig**2): break
        w=.4*w+.6*W
    assert err<2e-10 and left.min()>0 and right.max()<len(r)-2 and min(np.diff(a))>0, (err,it,left.min(),right.max(),min(np.diff(a)))
    mu+=.5*np.log1p(-2*m[-1]/r[-1])-mu[-1]
    return r,m,mu,d,Pi,w,err,it
if __name__=='__main__':star(float(sys.argv[1]),verbose=True)
