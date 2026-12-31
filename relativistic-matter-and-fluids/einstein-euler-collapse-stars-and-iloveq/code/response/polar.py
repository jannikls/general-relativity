"""Numerical, independent pressure-variable matching and axial Darboux exterior."""
import csv
import numpy as np
from scipy.integrate import solve_ivp
from radial import Background

def integrate(fun,y,start,end,tol):
    res=solve_ivp(fun,(start,end),np.asarray(y,dtype=complex).flatten(),
                  method='DOP853',rtol=tol,atol=tol/25)
    if not res.success: raise RuntimeError(res.message)
    return res.y[:,-1]

def radiation(M,w,angle,tol):
    # Axial Regge-Wheeler p = X_*/X along a ray in the first quadrant.
    ray=np.exp(1j*np.deg2rad(angle))
    def field(t,p):
        r=1+ray*t
        f=1-2*M/r
        return ray*(6*(r-M)/r**3-(p**2+w*w)/f)
    far=46/abs(w)
    r=1+ray*far
    A=3/(1j*w)
    B=(A-9*M)/(1j*w)
    p=integrate(field,[1j*w+A/r**2+B/r**3],far,0,tol)[0]
    f=1-2*M
    W=2/M+3*M*f/(2+3*M)
    # Z=(partial_*+W)X
    zlog=(W*W-4/M**2-w**2+W*p)/(p+W)
    k=zlog+6*(1+M+M*M)/(2+3*M)
    return (k-2-3*M)/f,k

def matching(bg,w,cow,angle=70,point=.39,tol=2e-11):
    # T = -Delta p / [(rho+p) (r/R)^2], u = xi^(log r)/f.
    def step(q,Y):
        J,K,u,T=Y.reshape(4,-1)
        r2,c,a,b,E,N,cs,jac=bg.profile(q)
        f=1-2*c
        B=c+b
        O=(w/E)**2
        H=0 if cow else ((O*r2*f-3*B)*J+(2-O*r2-N*(B+2*c-1))*K+2*(a+b)*T)/(2+3*c+b)
        V=(T-H/2-B*u/r2)/O
        dJ=-(2+1/f+(b-a)/f)*J+(H+K-4*(a+b)*V/r2)/f
        DK=H+3*J+(N-1)*K-2*(a+b)*u/r2
        if cow: dJ=DK=0*u
        du=(r2*(T/cs+H/2+K)-6*V-(c-a)*u)/f-3*u
        dB=a-c+2*b-(a+b)*N
        dT=-2*T+O*(r2*J/2-u)+DK/2-N*H+(dB*u+B*du)/r2
        return np.array([dJ,DK-2*K,du,dT]).flatten()*jac
    t0=bg.r2*(1/3+bg.sig)-(w*np.exp(bg.hc))**2/(2-4*bg.c)
    if cow:
        inside=[[0],[0],[1],[t0]]
        outside=[[0],[0],[1],[0]]
    else:
        J,K=radiation(bg.c,w,angle,tol)
        inside=[[2*bg.r2*(1+bg.sig)/3,2/3],[0,1],[1,0],[t0,.5]]
        outside=[[J,0],[K,0],[0,1],[0,0]]
    eps=5*tol
    a=integrate(step,inside,eps,point,tol).reshape(4,-1)
    b=integrate(step,outside,1-eps,point,tol).reshape(4,-1)
    A=np.column_stack([a,b])
    if cow: A=A[2:]
    return np.linalg.det(A),np.linalg.svd(A/np.linalg.norm(A,axis=0),compute_uv=False)[-1]

def refine(bg,w,cow):
    # One complex Newton correction from the published value, then alter match and ray.
    a,s=matching(bg,w,cow)
    D=(matching(bg,w+1.e-6,cow)[0]-a)*1.e6
    new=w-a/D
    b,s2=matching(bg,new,cow,62,.32,6e-12)
    deriv=(matching(bg,new+1.e-6,cow,62,.32,6e-12)[0]-b)*1.e6
    return new-b/deriv,s,abs(b/deriv),abs(D)
if __name__=='__main__':
    diffs=[]
    for j,line in enumerate(csv.DictReader(open('modes.csv'))):
        n,p,c,r,co,fr,fi,wr,wi,_=map(float,line.values())
        bg=Background(n,p)
        assert abs(bg.R-r)<2e-10 and abs(bg.c-c)<2e-10
        print('row',j+1,n,p,'R',bg.R,'C',bg.c,'Cowling reduction pct',100*(1-fr/co))
        for kind,w in [('cow',co),('f',fr+fi*1j),('w',wr+wi*1j)]:
            z,s,last,der=refine(bg,w,kind=='cow')
            print('%s %.12g %+.12gi |delta| %.4g smin %.4g second_step %.4g |Dprime| %.4g' %
                  (kind,z.real,z.imag,abs(w-z),s,last,der))
            diffs.append(abs(w-z))
            assert abs(w-z)<1.e-6 and (kind=='cow' or z.imag<0)
    print('PASS 30 local reconstructions. max |delta|',max(diffs))
