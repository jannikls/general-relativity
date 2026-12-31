"""Exploratory outgoing polar shooting. Floating point only. Length unit R."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root, minimize_scalar
import sys
__author__ = "Jannik Schilling"

def march(fun,start,end,y,tol,dense=False):
    a=solve_ivp(fun,(start,end),y,rtol=tol,atol=tol*.03,method="DOP853",dense_output=dense)
    if not a.success:
        raise ArithmeticError(a.message)
    return a.sol if dense else a.y[:,-1]

def exterior(c,w,tol,length):
    # Z and dZ/dr*, factored by exp(i omega r*), on a complex ray.
    ray=1j/w
    def fun(t,y):
        r=1+ray*t
        f=1-2*c/r
        m=c/r
        pot=2*f*(12+12*m+18*m*m+9*m**3)/(r*(2+3*m))**2
        z,d=y
        return ray/f*np.array([d-1j*w*z,(pot-w*w)*z-1j*w*d])
    z,d=march(fun,length,0,[1+0j,1j*w],tol)
    return np.array([((2-6*c-3*c*c)*z/(2+3*c)+d)/(1-2*c),
                     (6+6*c+6*c*c)*z/(2+3*c)+d])

class Star:
    def __init__(self,n,sig,tol=2e-10):
        self.n,self.sig,self.tol=n,sig,tol
        b=self.b=1 if n==1 else 2
        u=2*(n+1)*b*sig/((1+sig)*(1/3+sig))
        def bg(x,y):
            u,v=y
            q=1-x
            a=u*q**(n*b)
            p=sig*q**b
            g=(n+1)*b*sig*q**(b-1)*(1-2*x*v)/((1+p)*(v+a*p))
            return [(2*g-1)*u/x,((a-v)*g-v)/x]
        self.bg=march(bg,1e-12,1.,[u,u/3],tol*.1,True)
        self.U,self.c=self.bg(1.)
        self.R=np.sqrt(self.U/(4*np.pi*sig**n))
        self.M=self.c*self.R

    def det(self,w,cow=False,length=26):
        n,sig,c,b=self.n,self.sig,self.c,self.b
        tol=self.tol
        def data(x):
            u,v=self.bg(x)
            q=1-x
            r=x*u/self.U # r^2
            a=u*q**(b*n)
            p=sig*q**b
            B=v+a*p
            f=1-2*x*v
            g=(n+1)*b*sig*q**(b-1)*f/((1+p)*B)
            return r,x*v,x*a,x*a*p,f,x*B/f,w*w*(1+p)**(2*n+2)/(1-2*c),p*(1+1/n),g/x
        def h0(H,K,W,V,r,m,a,p,f,N,o):
            return ((-3*(m+p)+o*r*f)*H+(2-o*r-N*(3*m-1+p))*K+
                    2*(a+p)*(o*V+N*np.sqrt(f)*W/r))/(2+3*m-a)
        def fun(x,Y):
            H,K,W,V=Y.reshape(4,-1)
            r,m,a,p,f,N,o,cs,g=data(x)
            e=np.sqrt(f)
            h=h0(H,K,W,V,r,m,a,p,f,N,o) if not cow else 0
            L=o*V+N*e*W/r+h/2
            dH=-(3+(2*m+p-a)/f)*H+(h+K-4*(a+p)*V/r)/f
            dK=h+3*H+(N-3)*K-2*(a+p)*W/(e*r)
            dW=-3*W+(r*(L/cs+h/2+K)-6*V)/e
            dV=2*(N-1)*V-W/e+r*H
            return g*np.array([dH*(not cow),dK*(not cow),dW,dV]).ravel()
        inner=np.array([[2*self.U*(1+sig)/3,2/3],[0,1],[1,0],[-.5,0]],complex)
        if cow:
            inner=inner[:,:1].copy()
            inner[0]=0
            H=K=0
        else:
            H,K=exterior(c,w,tol,length)
        r,m,a,p,f,N,o,_,_=data(1.)
        outer=np.array([[0,H],[0,K],[1,0],[-N*np.sqrt(f)/o,-h0(H,K,0,0,r,m,a,p,f,N,o)/(2*o)]],complex)
        if cow:
            outer=outer[:,:1]
        cut=tol*.1
        left=march(fun,cut,.46,inner.ravel(),tol).reshape(4,-1)
        right=march(fun,1-cut,.46,outer.ravel(),tol).reshape(4,-1)
        matrix=np.hstack([left,right])
        if cow:
            matrix=matrix[2:]
        return np.linalg.det(matrix)

    def find(self,seed,cow=False,length=26):
        def fun(z):
            a=self.det(complex(*z),cow,length)
            return [a.real,a.imag]
        sol=root(fun,[seed.real,seed.imag],tol=3e-10)
        if not sol.success and np.linalg.norm(sol.fun)>2e-8:
            raise ArithmeticError((sol.x,sol.fun))
        return complex(*sol.x)

if __name__=="__main__":
    n,sig=map(float,sys.argv[1:3])
    star=Star(n,sig)
    print(star.c,star.M,star.R,flush=True)
    for seed in sys.argv[3:]:
        try:
            print(seed,star.find(complex(seed.strip('c')),'c' in seed),flush=True)
        except ArithmeticError as e:
            print(e,flush=True)
