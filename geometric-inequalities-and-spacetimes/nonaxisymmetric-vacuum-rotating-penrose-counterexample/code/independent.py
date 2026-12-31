"""Remote independent checks in embedded sphere coordinates. All p,U,F divided by amplitude."""
import numpy as np
from scipy.special import eval_legendre
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from math import exp
def f(t):
    if t<=0 or t>=2:return 0.
    return exp(1-1/(t*(2-t)))
z,w=leggauss(36)
phi=np.arange(80)*np.pi/40+0.013
z,phi=[x.flatten() for x in np.meshgrid(z,phi,indexing='ij')]
weights=np.repeat(w/160,80)
s=np.sqrt(1-z*z)
n=np.array([s*np.cos(phi),s*np.sin(phi),z]).T
Y=np.cross(np.eye(3)[2],n)
def dot(a,b):return (a*b).sum(axis=-1)
def avg(q):return weights@q
def project(a):return a-dot(a,n)[:,None]*n
ck=[project(q) for q in np.eye(3)]+[np.cross(q,n) for q in np.eye(3)]
def harmonic(m):
    u=n[:,0]+1j*n[:,1]
    return u**m,project((m*u**(m-1))[:,None]*np.array([1,1j,0]))
def packet(m,e):
    y,G=harmonic(m)
    y2,G2=harmonic(2*m)
    C,S=y.real,y.imag
    l=m*(m+1)
    mu=avg(S**2)
    assert abs(mu-[4/15,8/35][m-2])<5e-14
    def I(t):return quad(lambda r:f(r)**2,0,t,epsabs=2e-14,epsrel=2e-14)[0]
    def fields(t,omit=False):
        a=f(t);b=a*(2-2*t)/(t*(2-t))**2
        alpha=1+e*a*C
        dW=b*(G.imag/l+e*a*G2.imag/(4*m*(2*m+1)))
        B=-m*mu*e*I(t)
        c=(B-avg(dot(Y,dW)/alpha**2))/avg(dot(Y,Y)/alpha**2)
        p=(dW+(0 if omit else c)*Y)/alpha[:,None]**2
        return p,alpha,a*S,b*S,B
    def defects(omit=False):
        err=np.zeros(3)
        for t in [.17,.39,.78,1,1.27,1.6,1.84]:
            p,al,U,Ut,B=fields(t,omit)
            h=1e-4
            pt=sum(scale*fields(t+i*h,omit)[0] for i,scale in [(-2,1),(-1,-8),(1,8),(2,-1)])/(12*h)
            F=f(t)*(.5*al[:,None]*G.imag+1.5*e*U[:,None]*G.real)-pt
            rad=max(abs(avg(al*Ut*test-al**2*dot(p,grad))) for test,grad in [(S,G.imag),(y2.imag,G2.imag),(C,G.real),(z,ck[2])])
            err=np.maximum(err,[rad,max(abs(avg(dot(F,X))) for X in ck),abs(avg(dot(p,Y))-B)])
        return err
    r=defects()
    print('m',m,'eps',e,'J/eps^2',-m*mu*I(2)/2,'[radial moments, six CK max, flux]',r)
    assert np.max(r)<2e-10
    if e>.01:
        bad=defects(True)
        print('drop rotation term',bad)
        assert bad[1]>1e-3 and bad[2]>1e-3
    # Intrinsic trace-free Hessian via restriction of homogeneous polynomial.
    proj=np.eye(3)-n[:,:,None]*n[:,None,:]
    u=np.array([1,1j,0])
    H=(m*(m-1)*y**0*(n[:,0]+1j*n[:,1])**(m-2))[:,None,None]*np.outer(u,u)
    T=proj@H.imag@proj+(l/2-m)*S[:,None,None]*proj
    k=avg((T*T).sum(axis=(1,2)))/mu
    assert abs(k-l*(l-2)/2)<1e-10
    print('Hessian TF squared / mu',k)
for m in (2,3):
    for e in (1e-15,.022):packet(m,e)
