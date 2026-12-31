"""Public-data Eot-Wash forward model. Units are mm, g, fN m except where noted."""
import numpy as np
from scipy.special import jv,erfc,erfcx
from scipy.fft import dct
from scipy.interpolate import make_interp_spline
from scipy.optimize import least_squares
from numpy.polynomial import chebyshev as ch
from functools import lru_cache

table=np.genfromtxt('data/torque.csv',delimiter=',',dtype=None,encoding='utf8',names=True)
modes=[120,18,54]
S,DS=[np.tile(table[key],3) for key in ('s_um','ds_um')]
obs,err=[np.concatenate([table[k+str(m)] for m in modes]) for k in ('N','d')]
epochs=np.tile(np.searchsorted([6400,6800,6900],[int(x[3:7]) for x in table['id']]),3)
rad=np.repeat(np.array([[.376,5.046,.824,-1.216],[.961,3.579,.979,-4.715],[.722,2.717,.324,-2.862]]),95,axis=0).T
# Rows = pendulum, attractor. Thickness, removed mass, inner & outer radius, opening in degrees.
foil={120:((.05433,.65749,13.0032,22.9971,1.4915),(.09858,1.19856,13.0046,22.9980,1.4895)),
      18:((.05413,.22402,23.5052,25.9983,9.9809),(.09862,.40955,23.5062,25.9997,9.9837))}
def primitive(m,limit,degree):
    # Piecewise Chebyshev expansion of t J_m(t), integrated analytically.
    a=2.; n=int(limit/a)+1
    t=a*(np.arange(n)[:,None]+.5+.5*np.cos(np.pi*(np.arange(degree)+.5)/degree))
    c=dct(t*jv(m,t),type=2,axis=1).T/degree
    c[0]*=.5
    p=ch.chebint(c,lbnd=-1,scl=a/2)
    p[0,1:]+=np.cumsum(ch.chebval(1,p)[:-1])
    def at(x):
        i=(x/a).astype(int)
        return ch.chebval(2*(x/a-i)-1,p[:,i],tensor=False)
    return at

class Balance:
    def __init__(self,fine=False):
        if fine:
            u,w=np.polynomial.legendre.leggauss(8)
            k=((np.arange(3600)[:,None]+(1+u)/2)*.2).ravel()
            weight=np.tile(w*.1,3600)
        else:
            k=np.arange(1,7501)*.08
            weight=.08
        self.k=k
        self.z=np.geomspace(.036,3.25,172 if fine else 99)
        self.spectral={}
        for m in modes:
            n=120 if m==120 else 18
            P=primitive(m,k[-1]*26.1,19 if fine else 15)
            out=[]
            for e in [-.0006,.0002,.001]:
                f=8*np.pi**2*m*6.67430e-11*1e12*weight
                for h,mass,u,v,angle in foil[n]:
                    b=np.deg2rad(angle)+2*np.arctan(2*e/(u+v))
                    vol=n*h*b*((v+e)**2-(u-e)**2)/2
                    f=f*(mass/vol-.001162)*n*np.sin(m*b/2)/(m*np.pi)*(P(k*(v+e))-P(k*(u-e)))/k**2
                out.append(f)
            lo,mid,hi=out
            # epsilon = 0.2 + 0.4 p1 (um)
            self.spectral[m]=np.array([mid,(hi-lo)/4,(hi+lo-2*mid)/8]).T
        self.base=self.transform('N',0)
    def transform(self,name,r):
        k=self.k
        R=r*.001
        def slab(z):
            if name=='N':return np.exp(-z*k)/k**2
            if name=='G':
                a=k*R; b=z/(2*R)
                # use erfcx only on the positive branch
                V=np.exp(-a*a-b*b)
                H=(np.exp(-k*z)*erfc(a-b)+V*erfcx(a+b))/2
                return H/k**2+(2*R*V/np.sqrt(np.pi)-z*erfc(b)*np.exp(-a*a))/k
            n={'E':4,'Y':2,'K':1}[name]
            mu2=(n if n!=1 else 1)/R**2
            p=np.hypot(k,np.sqrt(mu2))
            u=p*z; a=mu2/(2*p*p)
            f=1
            if n>1:f+=a*(u+3)
            if n>2:f+=a**2*(u**2+7*u+15)/2+a**3*(u**3+12*u*u+57*u+105)/6
            return -k*np.exp(-u)/p**3*f
        rows=[]
        # Local polynomial in normalized gap displacement, built from log-gap quintics.
        nodes=5*np.cos((np.arange(6)+.5)*np.pi/6)
        for n in (120,18):
            h,t=[x[0] for x in foil[n]]
            z=self.z[:,None]
            w=(slab(z)-slab(z+h))-(slab(z+t)-slab(z+t+h))
            for m in ([120] if n==120 else [18,54]):
                grid=np.einsum('ij,jk->ik',w,self.spectral[m])
                interp=make_interp_spline(np.log(self.z),grid,k=5)
                samples=interp(np.log((S[:95,None]+3.9+1.4*nodes)*.001))
                rows.append(np.linalg.solve(np.vander(nodes,6,increasing=True),samples))
        return np.concatenate(rows)
    @lru_cache(maxsize=240)
    def coeff(self,name,r):
        if r==0:return self.base
        return self.transform(name,r)+(0 if name=='G' else self.base)

def predict(C,p,group=epochs):
    # Nuisances scaled to prior widths. Derivative of the Fourier-Bessel amplitude
    # only in Lee's propagated variance, as in the target reconstruction.
    z,e,g=p[:3]
    b=C[:,:,0]+e*(C[:,:,1]+e*C[:,:,2])
    f=np.einsum('ij,j->i',b,z**np.arange(6))
    df=np.einsum('ij,j->i',b[:,1:],np.arange(1,6)*z**np.arange(5))/1.4
    s=(S+3.9+1.4*z)*.001
    a,h,d,l=rad
    offset=p[3:][group]*.035
    corr=a+(1-a)*np.cos((h+d*np.exp(l*s))*offset)
    amp=(1+.005*g)*corr
    return f*amp,np.sqrt(err**2+(DS*df*amp)**2)

def fit(C,y=obs,aux=np.zeros(7),group=epochs,keep=slice(None),alt=None,start=None,width=None):
    if start is None:start=np.r_[0.,0.,0.,np.ones(4),([] if alt is None else [0.])]
    def fun(p):
        mean,sig=predict(C if alt is None else C+p[7]*alt,p,group)
        prior=p[:7]-aux
        if width is not None:prior=prior/width
        return np.r_[((mean-y)/sig)[keep],prior]
    def jac(p):
        return np.array([fun(p+1e-20j*v).imag/1e-20 for v in np.eye(len(p))]).T
    res=least_squares(fun,start,method='lm',jac=jac,ftol=3e-13,xtol=3e-13,gtol=3e-13,max_nfev=1000)
    if not res.success:res=least_squares(fun,res.x,method='trf',jac=jac,max_nfev=3000,ftol=1.e-10)
    assert res.success
    return res.fun@res.fun,res.x,res

if __name__=='__main__':
    bal=Balance()
    for name,r in [('N',0),('G',37),('Y',33),('E',35)]:
        cost,p,_=fit(bal.coeff(name,r))
        print(name,r,cost,p)
