if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Floating-point multiplier design only. Run."""
import numpy as np
from scipy.optimize import linprog
import sympy as sp
x,D,k,L,B=sp.symbols('x D k L B')
y=x+2;T=D*x+2;F=k*x*x+L*x+B+8/x
H=x*y/F
n=sp.diff(sp.log(x*y*F),x)/4
p=(2*D**2*x**3+7*D*x**2+(3-D)**2*x-4*D)/(y*T**2)
v=p/F+H*(n.diff(x)+n*n)+H.diff(x)*n/2
fun=sp.lambdify((x,D,k,L,B),[H,H.diff(x),H.diff(x,2),-v.diff(x), F.diff(x)/F**2, 2*(1/(T*F)).diff(x)],'numpy',cse=True)
def terms(d,r,N,grid=241):
    q=1-d;K=d*(1-r); C=4-2*q+2*K
    X=max(np.roots([2*K,C,0,-8]).real)
    t=X*np.logspace(-5,5,grid)
    h,h1,h2,g,A,J=fun(t,d,K,C,12-4*q+4*q*r/d)
    z=(t-X)/(t+X)
    z1=2*X/(t+X)**2; z2=-2*z1/(t+X); z3=-3*z2/(t+X)
    E=np.where(z*J>0,0,4)
    if q>0:
        E=np.maximum(E,((q*J/(2*A))**2-2.25)/q)
    base=np.where(z*J>0,g+A*E-np.sqrt(2.25+q*E)*J,g+A*E+np.sqrt(2.25+q*E)*J)
    base=np.where(z>0,np.minimum(base,g-1.5*J),np.maximum(base,g-1.5*J))
    base=np.where(z>0,np.minimum(base,g+4*A+np.sqrt(2.25+4*q)*J),np.maximum(base,g+4*A+np.sqrt(2.25+4*q)*J))
    base=np.where(abs(z)<1.e-9,0,base)
    cols=[]
    for j in range(1,N+1):
        a,b,c=j*z**(j-1),j*(j-1)*z**max(j-2,0),j*(j-1)*(j-2)*z**max(j-3,0)
        cols.append(np.r_[z**j*base-0.5*(h*(a*z3+3*b*z1*z2+c*z1**3)+1.5*h1*(a*z2+b*z1**2)+0.5*h2*a*z1),a])
    return np.array(cols).T,np.r_[t,-t]
def fit(ds,rs,N):
    A=np.vstack([terms(d,r,N)[0] for d in ds for r in rs])
    A=A/np.maximum(np.max(abs(A),axis=1)[:,None],1.e-100)
    ans=linprog(np.r_[np.zeros(N-1),-1.],np.c_[-A[:,1:],np.ones(len(A))],A[:,0],bounds=[(-100,100)]*N)
    print(ds[0],ds[-1],rs[0],rs[-1],N, ans.x,flush=True)
if __name__=='__main__':
    np.seterr(divide='ignore',invalid='ignore')
    for d in [.15,.1,.08,.07,.05,.03,.01]:
        A,t=terms(d,1,2,1001); v=A@np.array([1.,.4]); ii=v.argmin()
        print(d,t[ii],v[ii])
    for N in [2,3,4,5,6,8,10,12]:
        for rng in [[.01],[.01,.015,.02,.03,.05,.08,.1,.15],[.01,.05,.1,.2,.4,.7,1]]:
            fit(rng,[0,.1,.3,.5,.7,.9,1],N)
        fit([.01],[1],N)
