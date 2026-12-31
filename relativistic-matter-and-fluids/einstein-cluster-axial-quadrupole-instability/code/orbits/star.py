"""Independent static solver. Uniform centre quadrature staggered relative to the field.
Units G=c=1, proper radial momentum. Pressure is 4 pi r^2 times radial stress.
"""
import settings
import numpy as np
from scipy.interpolate import CubicSpline as CS
from scipy.special import expit
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
K=1331/1536
width2=1.e-4
norm=2*np.pi*quad(lambda s:np.exp(-1/(1-s)),0,1,epsabs=2e-15,epsrel=2e-14)[0]
def cold(r):
    y=np.clip(r,1,5)
    return K*(1-1/y)**2,np.where((r>1)&(r<5),2*K*(y-1)/y**3,0.)
def switch(t):
    x=np.clip(t,1e-10,1-1e-10)
    return expit(1/(1-x)-1/x)
def strength(r):
    m,d=cold(r)
    u=m/r
    return d*(1-3*u)*np.sqrt(d+u*(1-6*u))/(norm*(1-2*u)**2)*switch((r-1.03)/.06)*switch((5-r)/.08)
def kernel(dist,order):
    # integrate with x=p/sqrt(1+a/r^2) on [0,xmax]
    z,q=leggauss(order)
    xmax=np.sqrt(np.expm1(2*width2*(1-dist)))[:,None]
    x=xmax*((1+z)/2)
    s=dist[:,None]+.5*np.log1p(x*x)/width2
    W=xmax*q*np.exp(-1/np.maximum(1-s,1e-12))/width2
    gamma=np.sqrt(1+x*x)
    return np.column_stack(((W*gamma).sum(1),(W*x*x/gamma).sum(1)))
def integrate(r,value):
    Y=CS(r,value).antiderivative()
    return Y(r)-Y(r[0])
class Star:
    def __init__(self,n=500):
        self.n=n
        r=np.arange(0,6*n+1)/n+.5
        R=(np.arange(1.03*n,5*n)+.5)/n
        self.r=r
        wt=strength(R)/R/n
        table=np.linspace(-.025,1,2301)
        lookup=CS(table,kernel(table,40))
        w=cold(r)[0]/(r-2*cold(r)[0])
        ri,ci=None,None
        for it in range(160):
            mu=integrate(r,w/r)
            ell=r*r*w/(1-w)
            L=CS(r,ell)(R)
            v=CS(r,mu)(R)+.5*np.log1p(L/R**2)
            if it in (0,3,9,20,40):
                pairs=[]
                for l in range(0,len(r),200):
                    t=slice(l,l+200)
                    x=mu[t,None]-v+.5*np.log1p(L/r[t,None]**2)
                    a,b=np.nonzero(x<1.6*width2)
                    pairs.append((a+l,b))
                ri,ci=(np.concatenate(j) for j in zip(*pairs))
            y=L[ci]/r[ri]**2
            D=(mu[ri]-v[ci]+.5*np.log1p(y))/width2
            assert np.min(D)>-.025
            val=lookup(np.minimum(D,1))
            d,p=[np.bincount(ri,(1+y)*wt[ci]*val[:,i],len(r)) for i in [0,1]]
            mass=integrate(r,d)
            dw=(mass+r*p)/(r-2*mass)-w
            residual=np.max(abs(dw))
            if it>20 and residual<8e-13:break
            w+=.47*dw
        else: raise ArithmeticError(residual)
        self.M=mass[-1]
        mu+=.5*np.log1p(-2*self.M/r[-1])-mu[-1]
        self.mu=CS(r,mu)
        self.mass=CS(r,mass)
        self.ell=CS(r,ell)
        self.d=CS(r,d)
        self.p=CS(r,p)
        self.info=dict(n=n,M=self.M,fixed=residual,iterations=it,mu0=mu[0],
                       max2u=max(2*mass/r),min_ell_r=min(self.ell(R,1)),max_logE=max(v)+width2+mu[0],
                       pressure=max(p))
        assert min(self.ell(R,1))>0 and max(v)+width2+mu[0]<0 and d[0]==d[-1]==0
    def metric(self,r):
        x=np.clip(r,self.r[0],self.r[-1])
        k=np.sqrt(1-2*self.mass(x)/r)
        return k,np.where(r>self.r[-1],k,np.exp(self.mu(x)))
    def validate(self):
        # Independent direct p quadrature, no table or neighbour search
        R=1.03+(np.arange(9131)+.5)*3.97/9131
        L=self.ell(R)
        wt=strength(R)*3.97/(9131*R)
        v=self.mu(R)+.5*np.log1p(L/R**2)
        err=[]
        for r in np.linspace(.8553,6.1087,207):
            y=L/r**2
            D=(self.mu(r)-v+.5*np.log1p(y))/width2
            sel=D<1
            q=((wt*(1+y))[sel]@kernel(D[sel],28))
            err.append([r,abs(q[0]-self.mass(r,1)),abs(q[1]-self.p(r)),abs(r*self.mu(r,1)-(self.mass(r)+r*q[1])/(r-2*self.mass(r)))])
        e=np.array(err)
        self.info.update(d_check=max(e[:,1]),p_check=max(e[:,2]),w_check=max(e[:,3]),ann_d=max(e[(e[:,0]>3)&(e[:,0]<4.8),1]))
        return self.info
def metric0(r):
    from scipy.integrate import solve_ivp
    def rhs(x,y):
        m=K*(1-1/x)**2
        return m/(x*(x-2*m))
    m=cold(r)[0]
    k=np.sqrt(1-2*m/r)
    sol=solve_ivp(rhs,[5,1],[.5*np.log1p(-2*16*K/125)],rtol=1e-13,atol=1e-14,method='DOP853',dense_output=True)
    return k,np.where(r>5,k,np.exp(sol.sol(np.clip(r,1,5))[0]))
if __name__=='__main__':
    import json
    for n in (400,600,800): print(json.dumps(Star(n).validate()),flush=True)
