import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Independent polar shooting in x=b r/(a T sqrt(q)). Log r derivatives."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root,brentq
from scipy.linalg import null_space
import sys
def bg(q,x,y,c):
    G=1/(1-q*y*y); p=1+q
    m=c*G*(1+q*q*y*y+p*y/x)
    b2=1/(1-2*q*m)
    a=b2*(m+q*c*G*(1+y*y))
    B=-b2*c*p*y*G/x
    n=1+q*(B-a)
    X=x+y; Z=1+q*x*y
    U=-2*q*y-p*q*(x*B+y*a)
    R=2/p-a-q*x*y*B
    det=X*X-Z*Z
    return n,a,B,b2,G,X,Z,det,X*U-p*Z*R,(X*R-Z*U/p)/G
def bgres(q,x,Y,P):
    y,c=Y
    n,a,B,b2,G,X,Z,det,d,l=bg(q,x,y,c)
    return np.array([x*n*det*P[0]-l,x*n*det*P[1]-c*d])
def series(q,x,branch,N=10):
    y=(1-x)/(1-q*x)
    c=brentq(lambda c:bg(q,x,y,c)[-1],0,6)
    H=np.zeros((N+1,2))
    H[0]=y,c
    # coefficient extraction on auxiliary complex circle, analytic germ
    t=.063*np.exp(2j*np.pi*np.arange(40)/40)
    def res(k,p):
        H[k]=p
        z=np.polynomial.polynomial.polyval(t,H[:k+1])
        zp=np.polynomial.polynomial.polyval(t,np.arange(1,k+1)[:,None]*H[1:k+1])
        return (bgres(q,x+t,z,zp)/t**k).mean(axis=1).real
    def first(u):
        n,a,B,b2,G,X,Z,*_=bg(q,x,y,c)
        return res(1,[u,c*(-2*q*y-(1+q)*q*(x*B+y*a)-(1+q)*Z*G*x*n*u)/(x*n*X)])[0]
    f=first(0.)
    h=(first(1.)-first(-1.))/2
    roots=np.sort(np.roots([first(1.)-f-h,h,f]))
    u=roots[branch]
    first(u)
    for k in range(2,N+1):
        a=res(k,0)
        H[k]=np.linalg.solve(np.array([res(k,e)-a for e in np.eye(2)]).T,-a)
    return H
def evolve(fun,a,b,Y,tol=2e-11):
    R=solve_ivp(fun,(a,b),Y,method='DOP853',dense_output=True,rtol=tol,atol=tol*.003)
    if not R.success:raise ValueError((R.message,R.t[-1]))
    return R.sol
def background(q,i,seed=(2.34,1.67),e=1e-4,tol=2e-11,show=False):
    def ode(x,Y):
        n,a,B,b2,G,X,Z,det,d,l=bg(q,x,*Y)
        return np.array([l,d*Y[1]])/(x*n*det)
    def match(z,save=False):
        x,d0=z
        H=series(q,x,i)
        start=e
        # extrapolate centre through first correction
        y0=-2/(3*(1+q))
        def rc(p):
            y,c=p
            h=.001
            return bgres(q,h,[h*(y0+y*h*h),d0*h*h*(1+c*h*h)],[y0+3*y*h*h,2*d0*h*(1+2*c*h*h)])/np.array([h**3,h**4])
        y,c=root(rc,[0,0]).x
        C=evolve(ode,start,1,[e*(y0+y*e*e),d0*e*e*(1+c*e*e)],tol)
        S=evolve(ode,x-.04,1,np.polynomial.polynomial.polyval(-.04,H),tol)
        if save:return C,S,H
        return C(1)-S(1)
    if show:print('init',q,i,series(q,seed[0],i)[:2],match(seed))
    sol=root(match,seed,tol=1e-11)
    assert np.linalg.norm(sol.fun)<1e-8,sol
    x,d0=sol.x
    C,S,H=match(sol.x,True)
    xmax=1/np.sqrt(q) if q else 2e4
    E=evolve(ode,x+.04,xmax,np.polynomial.polynomial.polyval(.04,H),tol)
    def B(z):
        if abs(z-x)<.0400001:return np.polynomial.polynomial.polyval(z-x,H)
        return C(z) if z<1 else S(z) if z<x else E(z)
    print('q sonic central outer',q,x,d0,B(xmax),flush=True)
    return B,x,xmax
if __name__=='__main__' and 'test' in sys.argv:
    for i in [0,1]:
        try:background(0,i,show=True)
        except Exception as e:print(e)
def matrix(q,x,Y,s):
    y,c=Y
    n,a,bb,b2,G,X,Z,det,D,J=bg(q,x,y,c)
    D=D/det; J=G*J/det
    b=np.sqrt(b2); A=q*a; B=q*bb; p=1+q
    # state K/q, (H-K)/q², F/(x q^1.5), L, xW/sqrt(q), xV/sqrt(q)
    K,chi,fx,L,wx,vx=np.eye(6)
    H=K+q*chi; F=x*fx; W=wx/x; V=vx/x
    z2=q*x*x
    rhs=2*b2*c*G*(q*q*F*(1+y*y)-p*(y*L+(1+q*y*y)*W)-x*((1+q*q*y*y)*(L-q*H)+2*q*p*y*(W-q*F)))
    k=(rhs-(A*x*s*K+(1+2*b2-2*B)*F+x*s*(H-K)-x*(2*B*q*F*x-4*B*H+B*z2*s*K+2*(b2+1)*H+2*b2*K)))/(x*(1+A-s-B*z2))
    t=4*b*c*p*np.sqrt(G)*V
    j=-2*a*H+x*(2*B+s)*F+t*y
    f=(x*(2*k+(2*B+s)*H+s*K+q*j)-2*A*F-t)/(1-z2)
    ch=x*f+j
    h=k+q*ch
    # linearized frame energy, radial force, angular force
    dv=W/G
    t0=x*s*L+q*(x*D*H/2-F*(D-2))
    t1=-q*H*(D-2)/2
    r0=x*s*W+q*(x*H/2-F)*J
    r1=-q*H*J/2
    a1=-(h+A*H)/2
    b1=x*((s+B)*H+h)/2-f-A*F
    E=-(t0+y*t1+dv*(D-2)+p*(q*(y*r0+dv*x*J)+r1+q*(b1+y*a1+dv*a-2*F+x*(s*K+k)+y*(k-H))+2*dv-6*b*V/np.sqrt(G)))
    M=-(r0+y*r1+dv*J+a1+q*(y*b1+x*dv*bb)+(q*(y*t0+dv*x*D)+t1)/p)
    l=(X*E-p*Z*M)/det
    w=(X*M-Z*E/p)/det
    u=(-(x*s+y+q*(x*D+y*(D-2))/p)*V+b*(np.sqrt(G)*((1+q*y*y)*H+2*q*y*F)/2-L/(p*np.sqrt(G))))/X
    return np.array([k,ch,f/x-n*fx,l,x*w+n*wx,x*u+n*vx])/n
if __name__=='__main__' and 'mat' in sys.argv:
    for q in (0,.010485):
        B,x,m=background(q,1)
        for z in [1e-4,x+1e-6,m-1e-6]:
            M=matrix(q,z,B(z),.36)
            if z<1: print(M)
            print(z,np.linalg.eigvals(M))
def solve(q,tol=5e-10,e=.0005):
    B,xs,xe=background(q,1,e=e/2,tol=tol/30)
    H=series(q,xs,1)
    def det(s,verbose=False):
        def mat(x):return matrix(q,x,B(x),s)/x
        # centre eigenspace; normalize by K and xV
        R=(4*matrix(q,e,B(e),s)-matrix(q,2*e,B(2*e),s))/3
        C=np.linalg.svd(R-2*np.eye(6))[2][-2:].T
        C=C@np.linalg.inv(C[[0,5]])
        def step(a,b,Y,power=0):
            return evolve(lambda z,p:((mat(z)-power/z*np.eye(6))@p.reshape(Y.shape)).ravel(),a,b,Y.ravel(),tol)(b).reshape(Y.shape)
        C=step(e,1,C,2)
        # signed distance from sonic sphere; Taylor coefficients via Cauchy
        t=.023*np.exp(2j*np.pi*np.arange(32)/32)
        T=np.array([matrix(q,xs+u,np.polynomial.polynomial.polyval(u,H),s)*u/(xs+u) for u in t])
        R=[(T/t[:,None,None]**j).mean(axis=0).real for j in range(10)]
        A=R[0][3]
        L=np.eye(6)[:,[0,1,2,4,5]]
        L[3]=-A@L/A[3]
        P=[L]
        for j in range(1,len(R)):
            P.append(np.linalg.solve(j*np.eye(6)-R[0],sum(R[k]@P[j-k] for k in range(1,j+1))))
        u=.013
        I=step(xs-u,1,np.polynomial.polynomial.polyval(-u,P))
        O=np.polynomial.polynomial.polyval(u,P)
        # cone: integrate adjoint into interior, rescale leading exponent
        if q:
            delta=xe*2e-6
            N=-mat(xe-delta).T*delta
            N=2*N+mat(xe-2*delta).T*2*delta
            p=-np.trace(N)
            a=N[:,1].copy()
            a/=np.linalg.norm(a)
            def adj(z,w):return -mat(z).T@w-p*w/(z-xe)
            l=evolve(adj,xe-delta,xs+u,a,tol)(xs+u)
        else:
            N=mat(xe)*xe
            a=np.linalg.svd(N.T-2*np.eye(6))[2][-1]
            a[1]=0
            a/=a[0]
            l=evolve(lambda z,w:-mat(z).T@w+2*w/z,xe,xs+u,a,tol)(xs+u)
        D=np.block([[C,I],[np.zeros((1,2)),(l@O)[None,:]/np.linalg.norm(l)]])
        value=np.linalg.det(D)
        if verbose:print('match',s,value,np.linalg.svd(D)[1],flush=True)
        return value
    return det
if __name__=='__main__':
    F=solve(0,4e-11,6e-5)
    s=brentq(F,.341,.42,xtol=1e-11)
    print('q=0 s=%.11f'%s)
    if abs(s-.35215633035)>5e-9:raise ValueError('shooting comparison')
