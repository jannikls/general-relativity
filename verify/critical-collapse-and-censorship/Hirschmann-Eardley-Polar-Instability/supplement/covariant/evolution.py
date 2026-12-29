"""Linear ADM check with exact P2 angular basis and radial finite differences.
Prescribe zero lapse/shift perturbations. Evolve via spatial Ricci equations
(second-order ADM with extrinsic curvature eliminated) and both wave equations.
"""
from raw4 import *
from numpy.polynomial.chebyshev import chebfit,chebval,chebder
ctx.prec=220
n=164
data,p,s,v=load(n,2,0)
w=float(p[-1]);Z=float(1/p[2*n+1]);s=complex(s)
x=np.array(data[0],float)
coeff=chebfit(2*x-1,np.array(p[:-1],float).reshape(4,-1).T,65)
coeff[ :,1]*=Z
ev=chebfit(2*x[:-1]-1,np.array(v,complex).reshape(5,-1).T*x[:-1,None],65)
def profile(t,r,coef):
    z=-r/t
    a=z*z/Z**2
    x=9*a/(1+8*a)
    h=4*x*(1-8*x/9)
    q,d,e=[chebval(2*x-1,chebder(coef,j)) for j in range(3)]
    d=d*h;e=e*h*h+2*(1-16*x/9)*d
    return q,d,e

def turn(q):return np.array([-q[1],q[0]])
def rot(t,q):return np.cos(w*np.log(-t))*q-np.sin(w*np.log(-t))*turn(q)
def background(t,r):
    q,d,e=profile(t,r,coeff)
    P=d.copy();P[2:]+=w*turn(q[2:])
    R=e.copy();R[2:]+=w*turn(d[2:])
    T=R+P;T[2:]+=w*turn(P[2:])
    vals=np.stack([q,-P/t,d/r,T/t**2,-R/(t*r),(e-d)/r**2],axis=1)
    vals[2:]=rot(t,vals[2:])
    return vals
def init(r):
    bg=background(-1,r)
    (A,At,Ar),(B,Bt,Br)=bg[:2,:3]
    q,d,_=profile(-1,r,ev)
    H,j,K=q[:3];f=q[3:]
    a=A*B**2*H; b=A*r*j
    br=Ar*r*j+A*(d[1]+j)
    vals=np.array([A*H,K,0*r,0*r,*f])
    dt=d+s*q
    dt[3:]+=w*turn(f)
    hdot=At*H+A*dt[0]-2*br+At/(A*B**2)*a/2+Ar/A*b
    fdot=dt[3:]+a/(2*A*B**2)*bg[2:,1]-b/A*bg[2:,2]
    return np.array([vals,np.array([hdot,dt[2]-2*b/(A*r),-b,0*r,*fdot])])
def rk(rhs,t,y,h):
    a=rhs(t,y);b=rhs(t+h/2,y+h*a/2)
    c=rhs(t+h/2,y+h*b/2);d=rhs(t+h,y+h*c)
    return y+h/6*(a+2*(b+c)+d)
def run(N,acc):
    r=np.linspace(.45,2.55,N+1)
    dr=r[1]-r[0]
    def grad(a):
        return sum(w*(np.roll(a,-i,axis=-1)-np.roll(a,i,axis=-1)) for i,w in enumerate([0,45,-9,1]) if i)/(60*dr)
    def rhs(t,state):
        y,dy=state
        d2=(-490*y+sum(w*(np.roll(y,-i,axis=-1)+np.roll(y,i,axis=-1)) for i,w in enumerate([0,270,-27,2]) if i))/(180*dr**2)
        vals=np.stack([y,dy,grad(y),y*0,grad(dy),d2],axis=1)
        fields=np.concatenate([background(t,r),np.zeros((2,6,len(r))),vals])
        dd=np.array(acc(r,*fields.reshape(-1,len(r))))
        dd[:, :3]=0;dd[:, -3:]=0
        return np.array([dy,dd])
    state=init(r)
    steps=N//4
    h=.08/steps
    for i in range(steps):state=rk(rhs,-1+i*h,state,h)
    t=-.92
    bg=background(t,r);A,B=bg[:2,0]
    y,dy=state
    pr=y[2]-.5*r*r*grad(y[3])
    pt=-.5*r*r*dy[3]
    k=y[1]-2*pr/(A*r)
    f=y[4:]+pt/(A*B**2)*bg[2:,1]-pr/A*bg[2:,2]
    target=profile(t,r,ev)[0]*(-t)**(-s)
    target[3:]=rot(t,target[3:])
    inner=(r>1.15)&(r<1.85)
    def norm(a):return np.linalg.norm(a[...,inner])
    print('N',N,'tau',-np.log(-t),'relative errors k,phi',norm(k-target[2])/norm(target[2]),norm(f-target[3:])/norm(target[3:]),'abs ratio k',norm(k)/norm(profile(t,r,ev)[0][2]),flush=True)
if __name__=='__main__':
    acc=equations(2,True)
    for N in [100,200,400]:run(N,acc)
