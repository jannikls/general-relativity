"""Independent double-precision constrained solver and diagnostics. Only the C++ runs are interval proofs."""
import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
from verify import nums

def solve(w,seed,gradual):
    # Work with log(a), beta=diag(u+b,u-b,-2u), conjugate momenta and an algebraic Hubble rate
    g,C=60.,-9.
    h0=np.sqrt(16*(1-np.cos(1.05))/3)
    y0=np.r_[0.,0.,0.,0.,0.,4.2,5*h0/C,h0/30+np.array([seed,-seed,0]),np.full(3,h0**2/30),0.]
    def geom(y):
        a,u,b,i,j=np.exp(y[0]),*y[1:5]
        U,B=i/a**2,j/a**2
        n=w*np.exp(2*(u+b));m=w*np.exp(2*(u-b))
        gap=2*w*np.exp(2*u)*np.sinh(2*b)
        G=8*(n+m)*(B**2-gap**2/4)+24*gap*U*B
        return a,U,B,n,m,G
    def rhs(eta,y,damp,rad,report=False):
        a,U,B,n,m,G=geom(y)
        rho=y[13]
        d=np.zeros_like(y)
        if not rad:
            chi=y[5];v=y[6]/a**2;X,Y,Z=y[7:10];L=y[10:13]
            p=np.array([n/w,m/w,(w/n)*(w/m)])
            E=p*L;mag=np.array([-g*Y*Z-w*(X-Y),-g*X*Z-w*(Y-X),-g*X*Y])
            T=p*(L**2+mag**2)
            rho+=.5*np.sum(T)+.5*a*a*v*v+16*a**4*(1-np.cos(chi/4))
            d[5]=v;d[6]=-4*a**4*np.sin(chi/4)+C*np.dot(mag,E)-damp*a**3*v
            d[7:10]=E
            jac=np.array([[-w,w-g*Z,-g*Y],[w-g*Z,-w,-g*X],[-g*Y,-g*X,0]])
            d[10:13]=-jac.T@(p*mag)-C*v*mag-3*damp*a*L
            d[13]=damp*a*(a*a*v*v+3*np.dot(E,L))
            d[3]=(2*T[2]-T[0]-T[1])/6
            d[4]=(T[1]-T[0])/2
        H=np.sqrt((rho/a**2+3*U**2+B**2+(n-m)**2/4)/3)
        if report:return a,16/H,G,rho,y[13]/rho
        d[:3]=H,U,B;d[3]-=a*a*(n-m)**2/6;d[4]-=a*a*w*w*np.exp(4*y[1])*np.sinh(4*y[2])
        return d
    stages=[(0,.677,0,False),(.677,.70,1,False),(.70,12,0,True)] if gradual else [(0,.679,0,False),(.679,12,0,True)]
    pieces=[]
    for lo,hi,d,r in stages:
        s=solve_ivp(rhs,(lo,hi),y0,method='DOP853',args=(d,r),rtol=2e-12,atol=np.r_[2e-14,1e-16,1e-16,2e-12,2e-12,np.full(9,2e-14)],dense_output=True)
        assert s.success
        pieces.append((lo,hi,d,r,s.sol))
        y0=s.y[:,-1].copy()
        if not r:y0[13]=rhs(hi,y0,d,r,True)[3] if hi>=.679 else y0[13]
    def get(x):
        for lo,hi,d,r,f in pieces:
            if lo<=x<=hi:return rhs(x,f(x),d,r,True)
        raise ValueError(x)
    return get
def samples(task,w):
    sec=Path('results/arm64/'+task+'-512.txt').read_text().split('PASS')[int(w>0)]
    return np.array([[float((a+b)/2) for a,b in nums(l)] for l in sec.splitlines() if l.startswith(('[','1','0'))])
for task in ('helical','large','decay'):
    for w in (-8,8):
        get=solve(w,1e-3 if task=='large' else 1e-6,task=='decay')
        table=samples(task,w)
        ref=np.array([get(t) for t in table[:,0]])
        err=np.max(abs(table[:,5]-ref[:,2]))/np.max(abs(table[:,5]))
        aerr=np.max(abs(table[:,1]/ref[:,0]-1))
        print(task,w,'max G discrepancy / max sampled |G|',err,'max relative a discrepancy',aerr)
        assert err<2e-6 and aerr<1e-7
