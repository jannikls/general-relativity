"""Cylindrical vacuum packet. Real spin-0/1/2 Galerkin transforms in an orthonormal sphere frame."""
import numpy as np
from scipy.special import sph_harm_y, roots_legendre
from scipy.linalg import lu_factor,lu_solve
from numpy.polynomial import chebyshev as ch

def bump(t):
    x=t-1; y=np.maximum(1-x*x,1e-4); b=np.exp(1-1/y)
    return b, -2*x*b/y**2, b*(4*x*x/y**4-2/y**2-8*x*x/y**3)

# Real harmonics normalized in sphere average. Rows index coefficients.
class Angular:
    def __init__(self,L,m,extra=0):
        self.L=L; self.m=m
        z,w=roots_legendre(L+5+extra)
        n=2*L+10+2*extra
        z,phi=np.meshgrid(z,np.arange(n)*(2*np.pi/n),indexing='ij')
        z=z.ravel(); self.z=z; self.w=np.repeat(w/(2*n),n)
        self.s=s=np.sqrt(1-z*z); self.phi=phi=phi.ravel()
        yy=[]; ww=[]; ids=[]; vectors=[]; tensors=[]; factors=[]; vi=[]
        for l in range(L+1):
            for j in range(0,l+1,m):
                y,g,h=sph_harm_y(l,j,np.arccos(z),phi,diff_n=2)
                fac=np.sqrt((8 if j else 4)*np.pi)
                y*=fac; g*=fac; h*=fac
                u,v=g[:,0],g[:,1]/s
                lam=l*(l+1)
                a=h[:,0,0]+lam*y/2; b=h[:,0,1]/s-z*v/s
                if (l+j)%2==0:
                    ids.append((l,j)); yy.append(y.real)
                    ww.append(np.stack([u.real,v.real]))
                    if j:
                        vectors.append(np.stack([u.imag,v.imag]))
                        tensors.append(np.stack([a.imag,b.imag]))
                    else: continue
                else:
                    vectors.append(np.stack([-v.real,u.real]))
                    tensors.append(np.stack([-b.real,a.real]))
                factors.append(lam)
                vi.append((l,j))
        self.ids=ids; self.vi=vi
        self.l=np.array([i for i,j in ids]); self.la=self.l*(self.l+1)
        self.Y=np.array(yy); self.Pr=self.Y.T*self.w[:,None]
        self.D=np.array(ww).transpose(1,0,2).copy()
        self.V=np.array(vectors).transpose(1,0,2).copy()
        self.H=np.array(tensors).transpose(1,0,2).copy()
        self.factors=np.array(factors)
        self.C=s**m*np.cos(m*phi); self.S=s**m*np.sin(m*phi)
        self.dC=np.array([m*z*self.C/s,-m*self.S/s])
        self.dS=np.array([m*z*self.S/s,m*self.C/s])
    def invert(self,F):
        c=sum(f@(v.T*self.w[:,None]) for f,v in zip(F,self.V))/self.factors
        bad=self.factors==2
        compat=np.max(abs(c[:,bad]))
        c[:,bad]=0
        T=(-2*c/np.maximum(self.factors-2,1))@self.H
        return T,compat,np.max(abs(c@self.V-F))

def packet(A,t,e):
    # All K amplitudes divided by epsilon. B is averaged rotation flux divided by epsilon.
    m=A.m; C,S=A.C,A.S; dC,dS=A.dC[:,None],A.dS[:,None]; s,w=A.s,A.w
    f,fp,fpp=bump(t[:,None]); al=1+e*f*C; at=e*fp*C
    g,r=roots_legendre(120)
    meanS2=np.prod([2*k/(2*k+1) for k in range(1,m+1)])/2
    I=t[:,None]/2*(bump(t[:,None]*(1+g)/2)[0]**2@r)[:,None]
    B=-e*m*meanS2*I; Bt=-e*m*meanS2*f**2
    grad=fp*dS/(m*(m+1))+e*f*fp*(C*dS+S*dC)/(2*m*(2*m+1))
    gt=fpp*dS/(m*(m+1))+e*(fp**2+f*fpp)*(C*dS+S*dC)/(2*m*(2*m+1))
    def avg(H): return (H@w)[:,None]
    # Remove the analytically vanishing mean of d_phi W.
    h=-e*f*C*(2+e*f*C)/al**2
    d=avg(s*s/al**2)
    c=(B-avg(h*s*grad[1]))/d
    grad[1]+=c*s
    ct=(Bt-avg(h*s*gt[1]-2*s*at*grad[1]/al**3))/d
    gt[1]+=ct*s
    p=grad/al**2; pt=gt/al**2-2*at*p/al
    U=f*S
    F=.5*al*f*dS+1.5*e*f*U*dC-pt
    T,compat,div=A.invert(F)
    K2=1.5*U**2+2*np.sum(p*p+(T/al)**2,axis=0)
    return K2, U, B[-1,0]/(2*e), compat,div, np.max(abs(avg(p[1]*s)-B))

def interval(n,a,b,check=False):
    # Interpolate y'' at n-1 Gauss points and integrate twice; add two affine constants.
    N=n+3 if check else n-1
    x=-np.cos(np.pi*(np.arange(N)+.5)/N)
    x=np.r_[-1.,x,1.]
    V=ch.chebvander(x,n); d=(b-a)/2
    dd=np.eye(n-1); dd=np.pad(dd,((0,0),(2,0)))
    D=ch.chebint(dd,axis=0,scl=d)
    D[0,1]=1/d
    Y=ch.chebint(D,axis=0,scl=d); Y[0,0]=1
    return (a+b)/2+d*x,V@Y,V[:,:n]@D,V[:,:n-1]@dd

class Mesh:
    def __init__(self,n,edges,check=False):
        self.n=n; self.edges=edges
        self.dom=[interval(n,a,b,check) for a,b in zip(edges,edges[1:])]+[interval(n,1.,0.,check)]
        self.nb=len(self.dom); self.N=n+1
        self.t=np.concatenate([d[0] for d in self.dom[:-1]])
        self.x=self.dom[-1][0]
    def matrices(self,l,left,potential=None):
        N=self.N; B=self.nb; lam=l+.5
        M=np.zeros((N*B,N*B))
        for i,(x,Y,D,DD) in enumerate(self.dom):
            z=slice(i*N,(i+1)*N); stop=i==B-1
            L=-DD+lam**2*Y if not stop else -x[:,None]**2*DD-2*x[:,None]*D+l*(l+1)*Y
            if potential is not None and not stop:
                L+=potential[i*N:(i+1)*N,None]*Y
            M[z,z]=L
            if i==0: M[0,z]=D[0]-left*Y[0]
            else:
                M[i*N,z]=(-D[0]-.5*Y[0]) if stop else D[0]
                M[i*N,slice((i-1)*N,i*N)]=-self.dom[i-1][2][-1]
            if not stop:
                M[(i+1)*N-1,z]=Y[-1]
                M[(i+1)*N-1,slice((i+1)*N,(i+2)*N)]=-self.dom[i+1][1][0]
            else: M[-1,z]=Y[-1] if l else D[-1]
        return lu_factor(M)
    def evaluate(self,c):
        b=c.reshape(self.nb,self.N,-1)
        return tuple(np.vstack([d[k]@r for d,r in zip(self.dom,b)]) for k in (1,2,3))
    def rhs(self,F):
        v=F.copy().reshape(self.nb,self.N,-1)
        v[:,[0,-1]]=0
        return v.reshape(F.shape)

class Problem:
    def __init__(self,A,M,e,a):
        self.A=A; self.M=M; self.e=e; self.a=a
        t=M.t[:,None]; x=M.x[:,None]
        self.bg=np.exp(t/2)+a*np.exp(-t/2); self.bt=(np.exp(t/2)-a*np.exp(-t/2))/2
        self.ex=np.exp(1)+a*x/np.exp(1)
        self.K2,self.U,self.j,self.compat,self.div,self.flux=packet(A,M.t,e)
        self.tail=18*self.j**2*A.s**2*e**2
        f,fp,_=bump(t); C=A.C; h=f*C; hp=fp*C
        al=1+e*h; ll=A.m*(A.m+1)
        # RHS / epsilon. Analytically separate the entire first-order source.
        self.linear=-.5*h*self.bg-hp*self.bt-ll*h*self.bg/4
        self.L0=self.linear@A.Pr
        self.L0[:,0]=0
        self.q0=h*h*(3+2*e*h)/al**2*self.bg/4+hp*h*(3+3*e*h+e**2*h**2)/al**3*self.bt+ll*h*h*self.bg/(4*al)
        self.c2=-h*(2+e*h)/al**2; self.c1=-hp/al**3; self.c0=-ll*h/(4*al)
        self.cg=f*A.dC[:,None]/al
    def apply(self,c,check=False):
        M,A,e=self.M,self.A,self.e
        n=len(M.t); x=M.x[:,None]; y,d,dd=M.evaluate(c)
        u=y[:n]@A.Y; ut=d[:n]@A.Y; utt=dd[:n]@A.Y
        v=self.bg+e*u
        q=self.q0+self.c2*utt+self.c1*ut+self.c0*u+np.sum(self.cg*(y[:n]@A.D),axis=0)+self.K2/v**7/8
        far=self.ex+e*x*(y[n:]@A.Y)
        tail=x**3*self.tail/far**7/8
        if not check: return np.vstack([self.L0+e*(q@A.Pr), e*(tail@A.Pr)])
        L=(-dd[:n]+(A.la+.25)*y[:n])@A.Y
        Le=(-x*x*dd[n:]-2*x*d[n:]+A.la*y[n:])@A.Y
        res=max(np.max(abs(L-self.linear-e*q)),np.max(abs(Le-e*tail)))
        al=1+e*bump(M.t[:,None])[0]*A.C
        H=4*(self.bt+e*ut)*v**3-al*e*abs(self.U)
        ext=4*(.5*self.ex-self.a*x/np.exp(1)-e*x*(.5*y[n:]+x*d[n:])@A.Y)*far**3
        return res,np.min(H),np.min(ext),self.div,self.compat,self.flux

def solve(n,L,m,e,k):
    a=k*e; A=Angular(L,m); edges=[0,.045,.18,.55,1,1.45,1.82,1.955,2]
    M=Mesh(n,edges); pb=Problem(A,M,e,a)
    c=np.zeros((M.nb*M.N,len(A.ids)))
    ls=set(A.l)
    fac={l:M.matrices(l,(l+.5)*np.tanh(-(l+.5)*np.log(a))) for l in ls}
    for i in range(32):
        F=M.rhs(pb.apply(c)); old=c.copy()
        for l in ls:
            mask=A.l==l
            c[:,mask]=lu_solve(fac[l],F[:,mask])
        step=np.max(abs(c-old))
        if step<3.e-13: break
    if step>1.e-10: raise ArithmeticError(step)
    y,d,dd=M.evaluate(c)
    mass_shift=2*np.exp(1)*y[-1,0]/e
    mass=2*k+e*mass_shift
    b=(y[0]*np.exp(A.l*np.log(a))/(1+np.exp((2*A.l+1)*np.log(a))))@A.Y
    area_shift=4*k*k*((b*(4+e*b*(6+e*b*(4+e*b))))@A.w)
    area=4*k*k+e*area_shift
    Q=4*area*e*(4*k*mass_shift+e*mass_shift**2-area_shift)/pb.j**2
    # Rigorous formula for harmonic interior applied to finite coefficients (addition theorem).
    lam=A.l+.5
    inner=1-e*np.sum(abs(y[0])*np.sqrt(2*A.l+1)*(2*lam)**2*2)
    check=Problem(Angular(L,m,3),Mesh(n,edges,True),e,a)
    res,H,E,div,compat,flux=check.apply(c,True)
    print(','.join(str(z) for z in [m,e,k,n,L,i+1,pb.j,mass_shift,area_shift,mass,area,Q,
            e*res,res,e*div,compat,flux,inner,H,E,step]),flush=True)
if __name__=='__main__':
    import sys
    print('m,eps,a_over_eps,N,L,it,J_over_eps2,dM_over_eps2,dArea16_over_eps3,M_over_eps,Area16_over_eps2,Q,Ham,Ham_over_eps,divT,CK_over_eps,flux_over_eps,neck_margin,shell_margin,far_margin,step')
    for s in sys.argv[1:]:
        m,e,k,n,L=map(float,s.split(','))
        solve(int(n),int(L),int(m),e,k)
