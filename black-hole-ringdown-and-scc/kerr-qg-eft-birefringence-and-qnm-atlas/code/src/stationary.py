from verify import require
from calculate import *
from numpy import einsum as es
def source(a,r,x,g,q):
    # Petrov D reduces the Weyl-projected P=partial L/partial R to F C + G star C.
    # Both tensor factors are divergence free. Only scalar Hessians remain.
    N=len(r);d=np.zeros((N,4,4,4),complex); d[:,1:3]=g[:,1:3]
    dd=np.zeros((N,4,4,4,4),complex)
    dd[:,1,1],dd[:,1,2],dd[:,2,1],dd[:,2,2]=g[:,3],g[:,4],g[:,4],g[:,5]
    G=(d.transpose(0,2,1,3)+d.transpose(0,2,3,1)-d)*.5
    U=es('nij,njkl->nikl',q,G)
    z=es('njbc,njad->nabcd',U,G)+.5*(dd.transpose(0,3,1,2,4)+dd.transpose(0,1,3,4,2))
    C=z-z.swapaxes(3,4)
    # antisymmetric volume form with epsilon^(t r x phi)=1/Sigma
    import itertools
    ep=np.zeros((4,)*4)
    for p in itertools.permutations(range(4)):ep[p]=np.linalg.det(np.eye(4)[list(p)])
    S=r*r+(a*x)**2
    D=-.5*es('n,abef,nei,nfj,nijcd->nabcd',S,ep,q,q,C,optimize=True)
    R,X=coords(r,x)
    P=(R-1j*a*X)**(-3);Q=(R+1j*a*X)**(-3)
    A=24*(P*P+Q*Q);B=24j*(P*P-Q*Q)
    F=3*(P+Q);H=-3j*(P-Q)
    def hess(f):
        _,fr,fx,rr,rx,xx=f.jet()
        t=-U[:,1]*fr[:,None,None]-U[:,2]*fx[:,None,None]
        t[:,1,1]+=rr;t[:,1,2]+=rx;t[:,2,1]+=rx;t[:,2,2]+=xx
        return q@t@q
    h,i,j,k=map(hess,[F,H,A,B])
    def op(L,m,n,z):
        return z*L[0,0][:,None,None]*g[:,0]+2*(es('nacbd,ncd->nab',C,m)+es('nacbd,ncd->nab',D,n))
    return np.stack([op(48*(P*P*P+Q*Q*Q),h,i,.25),op(48j*(P*P*P-Q*Q*Q),-i,h,.25),
                     op(A*A,4*j,0*j,.5),op(B*B,0*k,4*k,.5),op(A*B,2*k,2*j,.5)],axis=1)
def components(a,r,x,E):
    # six regular contractions in the principal frame
    u=1-x*x;A=r*r+a*a;D=A-2*r
    tt,tp,pp=E[:,:,0,0],E[:,:,0,3],E[:,:,3,3]
    f=A*A*tt+2*a*A*tp+a*a*pp
    h=(a*u)**2*tt+2*a*u*tp+pp
    z=a*u*A*tt+(A+a*a*u)*tp+a*pp
    y=D*D*E[:,:,1,1];v=u*u*E[:,:,2,2]
    return np.stack([(f+y)*r*r/(D*D),(f-y)/D,(v+h)/u,(v-h)/(u*u),z*r/(D*u),E[:,:,1,2]*r],axis=1)
def equations(a,r,x):
    g=kerr(a,r,x);q=buf(np.linalg.inv(g[:,0]));b=kerr(a,r,x,basis=True)
    out=np.empty((len(x),6,4,6),complex)
    for j in range(6):
        f=np.zeros_like(b)
        if j==0:f=b
        else:f[:,:,j]=b[:,:,0]
        if j==1:f[:,:,3]=2*b[:,:,1];f[:,:,4]=b[:,:,2]
        if j==2:f[:,:,4]=b[:,:,1];f[:,:,5]=2*b[:,:,2]
        out[:,:,:,j]=components(a,r[:,None],x[:,None],lin(g,q,f))
    return out,-components(a,r[:,None],x[:,None],source(a,r,x,g,q))
def charges(a):
    # fixed T,Omega corrections from on-shell Gibbs free energy, differentiated in chi
    y,d=sp.roots_legendre(64); x=y[None,:];u=(1+y[:,None])/2
    def gibbs(t):
        R=1+np.sqrt(1-t*t);r=R/u
        p=(r-1j*t*x)**-3;q=(r+1j*t*x)**-3
        v=-np.outer(d,d)*R/u**2*(r*r+(t*x)**2)/16
        return np.array([np.sum(v*f) for f in (48*(p**3+q**3),0,(24*(p*p+q*q))**2,(24j*(p*p-q*q))**2,0)]).real
    b=np.sqrt(1-a*a);L=-a/(b*b*(1+b));O=a/(2*(1+b));D=1/(2*b*(1+b))-L*O
    h=.0007*(1-a)
    g=gibbs(a);dg=(gibbs(a-2*h)-8*gibbs(a-h)+8*gibbs(a+h)-gibbs(a+2*h))/(12*h)
    n=np.array([4,4,6,6,6])
    return (2-n)*g,-(dg+(1-n)*g*L)/D
def cheb(z,n,order=0):
    c=np.polynomial.chebyshev
    return c.chebval(z,c.chebder(np.eye(n),order)).T
class Stationary:
    def __init__(self,a,n,k,tilt=.87):
        self.a=a;self.rp=1+np.sqrt(1-a*a);self.b=1.38*np.exp(1j*tilt)
        self.n=n;self.k=k;self.end=1/(1-min(.052,.23*(self.rp-1))/abs(self.b))
        nr,nx=n+4,k+3
        y=np.cos((np.arange(nr)+.5)*np.pi/nr)
        u=(y+1)*self.end*.5
        R=self.rp+self.b*(1/u-1);X=sp.roots_legendre(2*nx)[0][nx:]
        r,x=np.repeat(R,nx),np.tile(X,nr)
        C,B=equations(a,r,x)
        w=np.repeat((1.02-y*y)**.25,nx)
        C*=w[:,None,None,None];B*=w[:,None,None]
        y1=-2*u*u/(self.b*self.end);y2=4*u**3/(self.b**2*self.end)
        anchor=2/self.end-1;v=cheb(np.array([anchor]),n)[0]
        base=cheb(y,n);first=cheb(y,n,1);second=cheb(y,n,2)
        self.coeff=np.zeros((5,4,n,k),complex)
        self.error=np.zeros(5);self.spread=np.zeros(5)
        self.dM,self.dJ=[buf(i) for i in charges(a)]
        for parity,ops in [(0,[0,2,3]),(1,[1,4])]:
            if a==0 and parity:continue
            # eliminate constant radial coefficient. Metric falloff at infinity,
            # dragging perturbation vanishes on the horizon.
            dim=4*(n-1)*k
            M=np.zeros((len(r)*6+n,dim),complex,order='F')
            rhs=np.zeros((M.shape[0],len(ops)),complex,order='F')
            rhs[:-n]=B[:,:,ops].reshape(-1,len(ops))
            pol=[cheb(X,2*k,z)[:,parity::2] for z in range(3)]
            radial_first=first*y1[:,None];radial_second=second*y1[:,None]**2+first*y2[:,None]
            edges=[]
            for j in range(4):
                off=v if j==3 else (-1.)**np.arange(n);edges.append(off[1:])
                U=[base-off,radial_first,radial_second];s=slice(j*(n-1)*k,(j+1)*(n-1)*k)
                for d,(h,i) in enumerate([(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]):
                    col=es('abc,ai,bj->abcij',C[:,:,j,d].reshape(nr,nx,6),U[h][:,1:],pol[i])
                    M[:-n,s]+=col.reshape(-1,(n-1)*k)
                    del col
                if j in (1,2):
                    M[-n:,s]=(3-2*j)*np.repeat((base[:n,1:]-off[1:]),k,axis=1)
            scale=np.sqrt(es('ij,ij->j',M.real,M.real)+es('ij,ij->j',M.imag,M.imag))
            M/=scale
            _,sol,info=la.lapack.zgels(M,rhs,lwork=64*dim+len(M),overwrite_a=1,overwrite_b=1)
            require(info==0, 'stationary.py:110')
            del M,_
            self.error[ops]=la.norm(sol[dim:],axis=0)/np.maximum(1e-200,la.norm(B[:,:,ops].reshape(-1,len(ops)),axis=0))
            co=self.coeff[ops];co[:,:,1:,:]=(sol[:dim]/scale[:,None]).T.reshape(len(ops),4,n-1,k)
            co[:,:,0,:]=-es('aijk,ij->aik',co[:,:,1:,:],np.array(edges))
            self.coeff[ops]=co
            F=es('j,oijk,xk->oix',v,co,pol[0])
            dl=(F[:,0]-F[:,1])/2-2*a*(1-X**2)*F[:,3]/(self.rp**2+a*a*X**2)
            self.spread[ops]=abs(dl-dl.mean(1)[:,None]).max(1)
            if parity==0:
                t=dl.mean(1);b=self.rp-1
                self.dM[ops]-=b*t;self.dJ[ops]-=a*b*(2+b)*t
    def metric(self,r,x):
        T=cheb(2/(1+(r-self.rp)/self.b)/self.end-1,self.n)
        X=cheb(x,2*self.k)
        b=kerr(self.a,np.repeat(r,len(x)),np.tile(x,len(r)),basis=True)[:,:,0]
        return np.array([es('in,nijk->njk',es('ri,aij,xj->arx',T,c,X[:,(op in [1,4])*1::2],optimize=True).reshape(4,-1),b) for op,c in enumerate(self.coeff)])
if __name__=='__main__':
    for s in sys.argv[1:]:
        a=float(s);t=time.time()
        B=Stationary(a,24,9)
        print(a,B.error,B.spread,B.dM,B.dJ,time.time()-t)
        print(solve(a,2,2,B,168,32),resource.getrusage(0).ru_maxrss,flush=True)
