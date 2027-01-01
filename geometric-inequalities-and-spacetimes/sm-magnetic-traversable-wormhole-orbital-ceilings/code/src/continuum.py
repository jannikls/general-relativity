"""Exploratory floating-point quadrature. See documents for separate interval bounds."""
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq, minimize_scalar
import sys
pi=np.pi
P=1.220890e19
H,W,Z=125.20,80.3692,91.1880
ein=.51099895e-3
b=41/6
a=127.951*(1-.23122)
def scales(q):
    g=brentq(lambda g:4*pi/g+b/(2*pi)*np.log(P*np.sqrt(g/(2*pi*q))/Z)-a,.08,.32)
    R=np.sqrt(pi/g)*q/P
    C=R**3*P**2/(1-b*g/(16*pi*pi))
    return R,C,(1+g*a/(4*pi))/2,g
def gl(n):
    w,c=roots_legendre(n)
    return (w+1)*.5,c*.5
# h=1-flux inside a line. Integrate analytically split panels at both kinks.
def xyz(h,v):
    t=1-v*v
    u=(t+np.sqrt(t*t+4*h*h*v*v))/(2*h)
    s=u*u-v*v
    B=4*np.sqrt(4*u*u*v*v+s*t)/s**2
    J=np.sqrt((u/h)*(1+4*v*v*u*u*(u*u-1)/(t*(u*u+v*v)**2)))
    return B,J
def boundary(h,t):
    l=np.zeros_like(h);r=l+1
    for _ in range(47):
        v=.5*(l+r); above=xyz(h,v)[0]>t
        l=np.where(above,l,v);r=np.where(above,v,r)
    return np.where(4*h**3>=t,0.,.5*(l+r))
def lines(x,n):
    r,w=gl(n);v,c=gl(n)
    a0=x*x; a1=a0*(W/H)**2
    u=(x/2)**(2/3)
    # Include boundary layers for heavy channels.
    knots=np.unique(np.clip([0,.001,.02,u*(W/H)**(2/3),u*.95,u*.995,u*.9999,u*.9999999,u,1],0,1))
    h=(knots[:-1,None]+np.diff(knots)[:,None]*r).reshape(-1,1)
    weights=(np.diff(knots)[:,None]*w).reshape(-1)
    low=boundary(h,a1); high=boundary(h,a0)
    # Square change of variable cancels the Higgs square-root endpoint.
    mid=high-(high-low)*v**2
    B,J=xyz(h,mid)
    I=np.sum(J*np.sqrt(np.clip((a0-B)/(a0-a1),0,1))*2*v*c,axis=1,keepdims=True)*(high-low)
    K=np.sum(xyz(h,low*v)[1]*c,axis=1,keepdims=True)*low
    J0=np.sum(J*2*v*c,axis=1,keepdims=True)*(high-low)
    # Full length by splitting off the small h boundary layer at the focus.
    cuts=[high,np.maximum(high,1-10*h),np.maximum(high,1-h),np.ones_like(h)]
    T=sum(np.sum(xyz(h,j+(k-j)*v)[1]*c,axis=1,keepdims=True)*(k-j) for j,k in zip(cuts,cuts[1:]))
    return weights,(I+K).ravel(),(K+J0+T).ravel()
def weights(q,x,n,quarks,em=1):
    w,i,l=lines(x,n)
    d=np.sqrt(q)*x/H
    masses=[ein*em,.1056583755,1.77693]
    if quarks:masses.extend([.00216,.00470,.0935,1.273,4.183,172.6])
    # arccos(sech(z)) = pi/2 - 2*atan(exp(-z))
    a=4/pi*np.arctan(np.exp(-np.outer(masses,d*i)))
    f=np.sum(a*(2-a),axis=0)+(0 if quarks else 6*(i==0))
    return w,l*d/pi,f
def residual(q,x,n,quarks,em=1,kap=1,cut=1,detail=False):
    R,C,chi,g=scales(q)
    d=x*np.sqrt(q)/H
    w,L,f=weights(q,x,n,quarks,em)
    y0=np.sqrt(4*chi*R/d**3)/kap
    y=max(y0,np.sqrt(9*q)/(C*cut))
    def fun(t):
        return np.dot(w,(3+f)/(1+L*t)**2-3)-16*C*t/q
    if detail:
        z=brentq(fun,0,10*q/(16*C),xtol=1e-50)
        eb=q*z/8*np.dot(w,(3+f)/(1+L*z)-3)-C*z*z
        return [q,x,fun(y),d*1.973269804e-16,1.973269804e-16/z,eb,16*C*z/(9*q)]
    return fun(y)
def close(n,quarks,em=1):
    def peak(q):
        return minimize_scalar(lambda x:-residual(q,x,n,quarks,em),bounds=(1,1.37),method='bounded',options={'xatol':1e-8})
    q=1e12*brentq(lambda u:peak(u*1e12).fun,4,7,xtol=1e-9)
    print(n,quarks,em,'q x residual d_m ell_m Eb_GeV ceff_ratio',*residual(q,peak(q).x,n,quarks,em,detail=True),flush=True)
if __name__=='__main__':
    for n in [12,22,40,64,96]:
        for quarks in (False,True):close(n,quarks)
    close(40,False,1.38)
    for x in (1.1,1.15207,1.2):
        print('at 5.41e12',x,residual(5.41e12,x,64,False))
