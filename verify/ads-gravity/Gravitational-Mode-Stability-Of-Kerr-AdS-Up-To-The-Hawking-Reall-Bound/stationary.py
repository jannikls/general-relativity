if not __debug__: raise SystemExit("Unoptimized Python required")
"""Floating point check of the illustrative synchronous solution."""
from numpy.polynomial import Polynomial as Poly
import numpy as np
from scipy.special import eval_jacobi,roots_jacobi
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def angular(m,a,W,N):
    X=1-a*a
    x,w=roots_jacobi(3*N+20,m+2,m-2)
    p=1-x*x
    B=1-a*a*x*x
    s=np.sqrt(p)
    mat=[]
    deriv=[]
    for j in range(N):
        f=eval_jacobi(j,m+2,m-2,x)
        g=(j+2*m+1)/2*eval_jacobi(j-1,m+3,m-1,x) if j else 0
        norm=np.sqrt(w/np.dot(w,f*f))
        mat.append(f*norm)
        deriv.append(norm*(-s*g+((m*x+2)/s+(X*m/s-a*W*s)/B+2*(x/s+a*a*x*s/B))*f))
    F=np.array(mat)
    G=np.array(deriv)
    H=np.einsum('ij,kj,j->ik',G,G,B)+np.einsum('ij,kj,j->ik',F,F,6*a*W*x-6*a*a*x*x)
    return np.linalg.eigvalsh(H)[0]
def corrected(a,m=12,R=.5,N=16,eps=1e-6,tol=2e-10,detail=False):
    W=(1-a*a)*m*a/(R*R+a*a)
    lam=angular(m,a,W,N)
    M=(R*R+a*a)*(1+R*R)/(2*R)
    X=Poly([0.,1.])
    A=1+a*a*X**2
    P=A*(1+X**2)-2*M*X**3
    E=4+2*(1+a*a)*X**2-2*M*X**3
    U=1-R*R*X**2
    real=E**2*A**2-P*(18+2*(1+a*a)*X**2)*A**2+P*E*A-(2-a*a*X**2)*P**2
    imag=2*W*(-E*U+4*P)
    V=Poly(real.coef[2:])+(P*lam-W**2*U**2-1j*Poly(imag.coef[1:]))*A**2
    def rhs(x,y):
        c=A(x)/P(x)
        return [-c*y[1],-c*V(x)*y[0]/A(x)**4]
    kap=-P.deriv()(1/R)/A(1/R)
    y,z=solve_ivp(rhs,(1/R-eps,0),[1+0j,kap],rtol=tol,atol=tol*.01,method='DOP853').y[:,-1]
    if detail: print('a lambda Re(Rprime/R) Im(Rprime/R) Omega',a,lam,(z/y).real,(z/y).imag,a*(1+R*R)/(R*R+a*a))
    return (z/y).real

def spectral(m,a,w,N):
    x,q=roots_jacobi(4*N+32,m-2,m+2)
    B=(1-x*x)*(1-a*a*x*x)
    b=1+a*a
    U=a*w*(1-x*x)-m*(1-a*a)
    V=(U+2*b*x-4*a*a*x**3)**2/B-8*a*w*x+3*b-18*a*a*x*x
    val=[]
    deriv=[]
    for j in range(N):
        p=eval_jacobi(j,m-2,m+2,x)
        dp=(j+2*m+1)/2*eval_jacobi(j-1,m-1,m+3,x) if j else 0
        norm=np.sqrt(q/np.dot(q,p*p))
        val.append(norm*p)
        deriv.append(norm*(dp+(2-m*x)/(1-x*x)*p))
    H=np.einsum('ij,kj,j->ik',val,val,V)+np.einsum('ij,kj,j->ik',deriv,deriv,B)
    return np.linalg.eigvalsh(H)[0]
def compact(a,N):
    m=12
    R=.5
    b=1+a*a
    w=(1-a*a)*m*a/(R*R+a*a)
    lam=spectral(m,a,w,N)
    M=(R*R+a*a)*(1+R*R)/(2*R)
    def rhs(z,u):
        Y=1+z*z*(b+z*(-2*M+a*a*z))
        Yp=2*z*(b+z*(-3*M+2*a*a*z))
        Ypp=2*b+12*z*(-M+a*a*z)
        T=-1j*w*(1-R*R*z*z)
        Tp=2j*w*R*R*z
        return [u[1]/Y,((T+Yp)**2/Y-4*Tp-1.5*Ypp+lam)*u[0]]
    g=-(2*b/R-6*M/R**2+4*a*a/R**3)
    eps=1.e-7
    s=solve_ivp(rhs,(1/R-eps,0),[1+0j,-g],rtol=4e-13,atol=1e-14,method='DOP853')
    if not s.success:raise RuntimeError(s.message)
    v,d=s.y[:,-1]
    return (-d/v).real

if __name__=="__main__":
    vals=[compact(a,22) for a in (.28,.29)]
    if not vals[0]>0>vals[1]: raise ValueError("stationary bracket")
    x=brentq(lambda a:compact(a,22),.28,.29,xtol=1.e-14)
    y=brentq(lambda a:corrected(a,N=24,eps=1.e-7,tol=1.e-12),.28,.29,xtol=1.e-14)
    if abs(x-y)>1.e-10 or abs(x-.285623052)>5.e-10: raise ValueError("stationary estimate")
    print("Synchronous shooting (floating point only)")
    print("R=0.5 m=12 outward slopes %+.7f %+.7f"%tuple(vals))
    print("compact %.9f  second equation %.9f  Omega %.8f"%(x,y,x*1.25/(.25+x*x)))
