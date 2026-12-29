import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Numerical similarity profile in the fluid frame."""
import numpy as np
np.seterr(all="raise")
from scipy.optimize import root
def nodes(N,start=0,end=1):
    i=np.arange(N+1)
    x=start+(end-start)*np.sin(np.pi*i/(2*N))**2
    w=(-1.)**i
    w[[0,-1]]*=.5
    D=w[None,:]/w[:,None]/(x[:,None]-x[None,:]+np.eye(N+1))
    return x,D-np.diag(D.sum(axis=1))

def coeff(q,t,a,h,n):
    g=1+q
    m=t*n-2*(1+q*a)/g
    l=1-a+m-q*t*n
    H=(1+q*a)/(1-a)
    da=m*(1-q*t*a*a)+q*a*t*h*(1-H)-l*a
    dh=h*(2-g*t*n-2*q*a*t*n-2*l)
    return m,l,H,da,dh

def eq(q,t,D,X):
    a,h,n=X.reshape(3,-1)
    g=1+q
    m,l,H,da,dh=coeff(q,t,a,h,n)
    ra=2*t*l*(np.einsum("ij,j->i",D,a))-da
    rh=2*t*l*(np.einsum("ij,j->i",D,h))-dh
    rn=(t-1)*n-2*(1+q*a)/g+g*h/(1-a)
    return ra,rh,rn

def inside(q,N,guess=None):
    t,D=grid(q,N,0,1)
    g=1+q
    a0=-2/(1+3*q)
    if guess is None and q<.00999:
        guess=inside(.01,N)
        for k in np.arange(.009,q,-.001):
            guess=inside(k,N,guess)
    if guess is None:
        a1=-1.341117-3.8*q if q<.1 else .195-.66*(q-1/3)
        h0=15-36*q if q<.1 else 20
        h1=2*(1-a1)*(1+q*a1)/g**2
        a=a0+(a1-a0)*t*2/(1+t)
        h=h0/(1+(h0/h1-1)*t)
        n=(2*(1+q*a)/g-g*h/(1-a))/(t-1-(t==1))
        n[-1]=n[-2]
        if q>.1:
            z,u=(.8086689563184428,5.820980131635416) if q<.4 else (1.060526783893729,3.0005714819505838)
            a,h=guide(q,a0,u*(1-a0)**2/z**2,t)
            n=(2*(1+q*a)/g-g*h/(1-a))/(t-1-(t==1))
            n[-1]=n[-2]
        guess=np.array([a,h,n])
    def f(X):
        ra,rh,rn=eq(q,t,D,X)
        ra[0]=X[0]-a0
        a,n=X[N],X[-1]
        rh[0]=(1-q*q)*n*n+(q-3-a*(5*q+1))*n+a*(3*q+1)+2
        return np.r_[ra,rh,rn]
    # At t=0 both ODEs vanish except for one algebraic condition.
    # Replace the redundant zeroth-order density row by sonic compatibility at first order.
    sol=root(f,guess.ravel(),tol=1e-11)
    X=sol.x.reshape(3,-1)
    if not (np.max(abs(f(sol.x)))<1e-7 and coeff(q,t,*X)[1].min()>0):
        raise ValueError(('inner',q,N))
    if q<.1 and not -1.344-4.1*q<X[0,-1]<-1.34-3.4*q:raise ValueError('sonic strip')
    return X
def guide(q,a0,h0,points,init=1e-10,end=.9999999):
    from scipy.integrate import solve_ivp
    g=1+q
    def fun(t,y):
        a,h=y
        n=(2*(1+q*a)/g-g*h/(1-a))/(t-1)
        m,l,H,da,dh=coeff(q,t,a,h,n)
        return [da/(2*t*l),dh/(2*t*l)]
    sol=solve_ivp(fun,(init,end),[a0,h0],rtol=1e-11,atol=1e-12,method='DOP853',dense_output=True)
    if not sol.success:raise RuntimeError(sol.t[-1])
    return sol.sol(points.clip(init,end))

def grid(q,N,start,end):
    if start==1:
        u,D=nodes(N,0,(np.sqrt(end)-1)/(np.sqrt(end)+1))
        t=((1+u)/(1-u))**2
        t[-1]=end
        return t,((1-u)**3/(4*(1+u)))[:,None]*D
    scale=.25 if q>.1 and start==0 else .7 if start==0 else 1.8
    u,D=nodes(N,start/(start+scale),end/(end+scale))
    t=scale*u/(1-u)
    t[0],t[-1]=start,end
    return t,((1-u)**2/scale)[:,None]*D

def outside(q,N,X,end):
    t,D=grid(q,N,1,end)
    a1,h1,n1=X[:,-1]
    _,l,_,da,dh=coeff(q,1,a1,h1,n1)
    eps=1e-6
    a,h=guide(q,a1+eps*da/(2*l),h1+eps*dh/(2*l),t,1+eps,end)
    a[0],h[0]=a1,h1
    n=(2*(1+q*a)/(1+q)-(1+q)*h/(1-a))/(t-1+(t==1))
    n[0]=n1
    guess=np.array([a,h,n])
    def f(X):
        ra,rh,rn=eq(q,t,D,X)
        # constrain both fields at sound, dropping compatibility and one regular ODE
        rn[0]=X[0]-a1
        rh[0]=X[N+1]-h1
        ra[0]=X[2*(N+1)]-n1
        return np.r_[ra,rh,rn]
    sol=root(f,guess.ravel(),tol=1e-11)
    X=sol.x.reshape(3,-1)
    if not (np.max(abs(f(sol.x)))<1e-7 and coeff(q,t,*X)[1].min()>0):
        raise ValueError(('outer',q,N))
    return X
if __name__=='__main__':
    for q in [.01,1/3,.495644]:
        for N in [32,48]:
            X=inside(q,N)
            outside(q,N,X,1/q)
