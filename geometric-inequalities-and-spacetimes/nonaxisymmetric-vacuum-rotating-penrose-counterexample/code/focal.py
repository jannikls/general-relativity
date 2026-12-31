"""Two-focus spectral solver for spinning boosted binaries. Flat conformal metric."""
import numpy as np
from scipy.special import roots_legendre,lpmv,gammaln
from scipy.linalg import lu_factor,lu_solve
from numpy.polynomial import chebyshev as ch
from wave import Mesh
from controls import configs,Sphere,horizon

def basis(L,mu,phi):
    ls=[];js=[];Y=[]
    for l in range(0,L+1,2):
        for j in range(0,l+1,2):
            c=np.sqrt((2*l+1)*(2 if j else 1)*np.exp(gammaln(l-j+1)-gammaln(l+j+1)))
            Y.append(c*lpmv(j,l,mu)*np.cos(j*phi))
            ls.append(l);js.append(j)
    return np.array(ls),np.array(js),np.array(Y)

class Grid:
    def __init__(self,C,M,L,extra=0):
        d=C[3];T=M.edges[-1]
        z,w=roots_legendre(L+6+extra)
        nf=2*L+10+2*extra
        mu,phi=np.meshgrid(z,(np.arange(nf)+.125)*2*np.pi/nf,indexing='ij')
        mu=mu.ravel();phi=phi.ravel()
        self.l,self.j,self.Y=basis(L,mu,phi)
        self.Pr=self.Y.T*np.repeat(w/(2*nf),nf)[:,None]
        # u solves flat Laplacian with source regularized by the metric Jacobian
        x=M.x[:,None];self.x=x
        tau=np.vstack([M.t[:,None],T-np.log(np.maximum(x,1e-10))])
        a=np.cosh(tau);b=np.sinh(tau)
        rx=d*a*mu;ry=d*b*np.sqrt(1-mu**2)*np.cos(phi);rz=d*b*np.sqrt(1-mu**2)*np.sin(phi)
        K=[0]*6; self.bg=1.
        for sig in (-1,1):
            R=d*(a-sig*mu)
            n=((rx-sig*d)/R,ry/R,rz/R); W=(-n[1],n[0],0)
            P=sig*C[4];J=C[1]/2-d*C[4]
            self.bg=self.bg+.25/R
            for q,(i,j) in enumerate([(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]):
                K[q]=K[q]+1.5*P/R**2*((i==1)*n[j]+(j==1)*n[i]-n[1]*((i==j)-n[i]*n[j]))+3*J/R**3*(W[i]*n[j]+W[j]*n[i])
        self.F=d*d*(a*a-mu*mu)*sum((1 if j in (0,3,5) else 2)*v**2 for j,v in enumerate(K))/8
        self.F[len(M.t):]/=np.maximum(x,1e-10)
        self.F[-1]=0.
        self.mult=np.vstack([np.ones((len(M.t),1)),x])
        self.pot=a/np.maximum(b,1e-30);self.ang=1/np.maximum(b,1e-30)**2
        self.M=M
    def load(self,y):
        return self.F/(self.bg+self.mult*(y@self.Y))**7
    def check(self,c):
        y,d,dd=self.M.evaluate(c); n=len(self.M.t);x=self.x
        r=self.pot;f=self.l*(self.l+1)+self.ang*self.j**2
        left=-dd[1:n]-r[1:n]*d[1:n]+f[1:n]*y[1:n]
        right=-x*x*dd[n:]+(r[n:]-3)*x*d[n:]+(f[n:]+r[n:]-1)*y[n:]
        return np.max(abs(np.vstack([left,right])@self.Y-self.load(y)[1:]))

def factor(M,l,j):
    N=M.N;B=M.nb;T=M.edges[-1]
    F=np.zeros((N*B,N*B))
    for i,(x,Y,D,DD) in enumerate(M.dom):
        z=slice(i*N,(i+1)*N); far=i==B-1
        t=T-np.log(np.maximum(x,1e-10)) if far else np.maximum(x,1e-9)
        r=(1/np.tanh(t))[:,None];p=(l*(l+1)+j*j/np.sinh(t)**2)[:,None]
        L=-DD-r*D+p*Y if not far else -x[:,None]**2*DD+(r-3)*x[:,None]*D+(p+r-1)*Y
        F[z,z]=L
        if not i:F[0,z]=Y[0] if j else D[0]
        else:
            F[i*N,z]=(-Y[0]-D[0]) if far else D[0]
            F[i*N,slice((i-1)*N,i*N)]=-M.dom[i-1][2][-1]
        if not far:
            F[(i+1)*N-1,z]=Y[-1]
            F[(i+1)*N-1,slice((i+1)*N,(i+2)*N)]=-M.dom[i+1][1][0]
        else:F[-1,z]=Y[-1] if l else D[-1]
    return lu_factor(F)

def to_graph(C,L,M,c):
    # Re-expand regular u only on a short log-spherical collar for horizon()
    A=Sphere(L,2,2); P=Mesh(14,[-1.,-.4])
    d=C[3]; r=np.exp(P.dom[0][0][:,None])
    v=A.X[0]; R1=np.sqrt(r*r+d*d-2*r*d*v);R2=np.sqrt(r*r+d*d+2*r*d*v)
    z=2*r*v/(R1+R2);phi=np.arctan2(A.z,A.Ya[0])
    t=np.arccosh((R1+R2)/(2*d));y=np.zeros_like(t)
    curves=c.reshape(M.nb,M.N,-1)
    for i,(a,b) in enumerate(zip(M.edges,M.edges[1:])):
        mask=(t>=a)&(t<b)
        if not np.any(mask):continue
        X,Y,_,_=M.dom[i]
        co=np.linalg.solve(ch.chebvander((2*X-a-b)/(b-a),M.n),Y@curves[i])
        U=ch.chebval((2*t[mask]-a-b)/(b-a),co)
        y[mask]=(U*basis(L,z[mask],np.broadcast_to(phi,z.shape)[mask])[2]).sum(axis=0)
    y*=np.sqrt(r)
    cp=np.zeros((P.N*P.nb,len(A.ls)))
    cp[:P.N]=np.linalg.solve(P.dom[0][1],y@A.ps)
    return horizon(C,A,P,cp)

def solve(name,N,L):
    C=configs[name];d=C[3];J=C[1];T=np.log(2/d)
    edges=list(np.linspace(0,T+2,int(T/1.6)+4))
    M=Mesh(N,edges);G=Grid(C,M,L)
    fac=[factor(M,l,j) for l,j in zip(G.l,G.j)]
    y=np.zeros((M.N*M.nb,len(G.l)))
    for i in range(100):
        f=M.rhs(G.load(y)@G.Pr)
        c=np.column_stack([lu_solve(R,v) for R,v in zip(fac,f.T)])
        yn=M.evaluate(c)[0];step=np.max(abs(yn-y))
        if step<5.e-14:break
        y=yn
    if step>1e-11:raise ArithmeticError(step)
    mass=1+d*np.exp(edges[-1])*yn[-1,0]
    del fac,G
    check=Grid(C,Mesh(N,edges,True),L,4)
    err=check.check(c)
    area,r1,r2,ex,ep,hits=to_graph(C,L,M,c)
    print(name,N,L,i+1,step,mass,J,area,4*area*(mass**2-area)/J**2,err,r1,r2,ex,ep,hits,sep=',',flush=True)
if __name__=='__main__':
    import sys
    print('case,N,L,it,step,M,J,Area16,Q,Ham,rmin,rmax,exp,exp_projected,ah_it')
    for s in sys.argv[1:]:
        name,n,l=s.split(',')
        solve(name,int(n),int(l))
