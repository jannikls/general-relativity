"""Two-dimensional spectral test of the unseparated, positive, m=2 system.
Use interior Chebyshev points. No angular eigenvalue or separated solutions
enter construction of the pencil. This is floating point evidence only.
"""
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu
import json

def grid(n):
    phase=np.pi*(np.arange(n)+0.5)/n
    x=np.cos(phase)
    w=(-1.)**np.arange(n)*np.sin(phase)
    D=w[None,:]/w[:,None]/(x[:,None]-x[None,:]+np.eye(n))
    D-=np.diag(D.sum(axis=1))
    assert np.max(abs(D@x**3-3*x**2))<1e-10
    return x,sp.csc_matrix(D)

def solve(n):
    u,c,a=.215,1.02,.205
    h=1/(1+u+u*u+c*(1+u+c)+a*a)
    M=h*(1+u)*(1+c)*(u+c)/2
    q=h*u*c*(1+u+c)-a*a
    Xi=1+h*a*a
    dr=c-1
    v,D=grid(n)
    t,x=[y.ravel() for y in np.meshgrid((v+1)/2,v,indexing='ij')]
    r=1+t*dr
    R=sp.kron(2*D/dr,sp.eye(n))
    X=sp.kron(sp.eye(n),D)
    diag=sp.diags
    f=r+1j*a*x
    l=f.conj()
    Delta=h*(r-u)*(r-1)*(c-r)*(r+1+u+c)
    dDelta=lambda r: 2*r*(1-h*(2*r*r+a*a))-2*M
    V=np.sqrt((1-x*x)*(1+h*a*a*x*x))
    Bp=2*x*(h*a*a-1-2*h*a*a*x*x)
    F=3*(M-q/f)
    G=q*l/f**2
    # p,d have angular weight (1-x)^2, j,k the second weight below.
    b=np.sqrt((1+x)/(1-x))
    ratio=t*b
    def system(w):
        K=lambda r: 2*a*Xi-(r*r+a*a)*w
        W=2*Xi-a*(1-x*x)*w
        logder=(-2+1j*K(1)/dDelta(1))/(r-1)-1j*K(c)/dDelta(c)/(r-c)
        bp=-1j*K(r)/Delta+2*dDelta(r)/Delta-3/l
        bj=1j*K(r)/Delta+3/l
        L=(W-Bp)/V-3j*a*V/l
        N=(-W+Bp/2)/V+3j*a*V/l
        P=diag(Delta)@(R+diag(logder+bp))
        J=diag(ratio)@(R+diag(logder+bj+1/(r-1)))
        C=diag(ratio)@(-diag(V)@X+diag(N-V*(.5/(1+x)-1.5/(1-x))))
        A=-diag(V)@X+diag(L+2*V/(1-x))
        return sp.bmat([[P,C,None,diag(-2*(F-G)*t)],
                     [-A,J,diag(-2*(F+G)*b),None],
                     [None,diag(-2*f*ratio/l**2),diag(b)@P,diag(t)@A],
                     [diag(-f/l**2),None,-diag(1/t)@C,diag(1/b)@J]],format='csc')
    w0=.415-.003j
    T=system(w0)
    B=system(w0+1)-T
    rng=np.random.default_rng(550)
    y=rng.normal(size=T.shape[0])+1j*rng.normal(size=T.shape[0])
    lu=splu(T)
    for it in range(20):
        z=lu.solve(B@y)
        dw=-1/np.vdot(y,z)
        y=z/np.linalg.norm(z)
    w=w0+dw
    residual=np.linalg.norm(system(w)@y)/np.linalg.norm(B@y)
    return w,residual

if __name__=='__main__':
    target=complex(*map(float,json.load(open('independent/qnm.json'))['.215']['omega']))
    for n in [6,8,10,12,14,16]:
        w,res=solve(n)
        print(n,4*n*n,w,abs(w-target),res,flush=True)
        assert res<1e-10 and abs(w-target)<{6:2e-7,8:1e-9,10:1e-11}.get(n,2e-12)
