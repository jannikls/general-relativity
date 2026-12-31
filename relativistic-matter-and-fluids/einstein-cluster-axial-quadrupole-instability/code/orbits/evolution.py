"""Linear axial IVP. Canonical Fourier amplitudes and a constrained radiative field.
Only equations/DF and measurement convention are shared with the manuscript.
"""
import settings
import numpy as np
from scipy import sparse as sp
from scipy.interpolate import BSpline
from scipy.integrate import cumulative_simpson
from scipy.sparse.linalg import splu
from scipy.special import roots_legendre
from star import Star,cold,metric0,width2,strength
import json,time,sys
D=lambda x:sp.diags(x,format='csr')
def packet(x,carrier):
    v=1-((x-3.95)/.53)**2
    return np.exp(1-1/np.maximum(v,1.e-12))*np.cos(carrier*(x-3.95))

class Mesh:
    def __init__(self,N,metric,carrier,outer=5100):
        self.N=N
        r=list((np.arange(8*N+1)+.5)/N)
        while r[-1]<outer:r.append(r[-1]+min(4,1/N*1.04**(len(r)-8*N)))
        r=np.array(r)
        k,a=metric(r)
        # optical spacing by Simpson
        mid=(r[1:]+r[:-1])/2
        km,am=metric(mid)
        inv=1/(k*a)
        dy=np.diff(r)*(inv[1:]+inv[:-1]+4/(km*am))/6
        self.r=x=r[1:-1]
        self.a=a[1:-1]
        self.k=k[1:-1]
        self.vol=vol=(dy[:-1]+dy[1:])/2
        self.A=4*x*x
        self.B=(self.a/x**2)**2
        self.Af=4*mid**2
        self.dy=dy
        self.G=sp.diags([-1.,1.],[-1,0],(len(mid),len(x)),format='csr')
        self.grad=D(1/dy)@self.G
        self.div=-D(1/vol)@self.G.T
        self.P=packet(x,carrier)
        self.carrier=carrier
        self.rc=np.argmin(abs(x-3.95223))
        self.ann=(x>=3)&(x<=4.8)
        self.dx=vol*self.a*self.ann
    def measure(self,t,C,H):
        Z=self.a*C/self.r**4
        Q=H/(16*np.pi*self.a*self.r**2)
        return [t,np.sqrt(np.sum(self.dx*Z**2)),np.sqrt(np.sum(self.dx*Q**2)),np.sum(self.dx*self.P*Z),Z[self.rc]]

def cold_run(m,dt,stop):
    r,a,k=m.r,m.a,m.k
    mass,d=cold(r)
    u=mass/r
    w=u/k**2
    L=r*np.sqrt(w/(1-w))
    e=1/np.sqrt(1-w)
    A=a/e
    om=a*np.sqrt(w)/r
    Hrr=a*e*(d*(1+2*w)+w*(1-6*u))/r**2
    Hrl=-2*k*(1-w)*om/r
    Hll=(1-w)*a/e/r**2
    K=2*d*L/e
    n=len(r)
    # active variables restricted to material, avoid evolving exterior test particles
    idx=np.flatnonzero(d>0)
    pick=sp.eye(n,format='csr')[idx]
    sizes=[n,n]+[len(idx)]*8
    units=sp.eye(sum(sizes),format='csr')
    slots=[units[j:j+i] for j,i in zip(np.cumsum([0]+sizes),sizes)]
    W,S=slots[:2]
    g,f,z,y,X,Y,P,Q=[pick.T@v for v in slots[2:]]
    avg=sp.diags([.5,.5],[0,1],shape=(n,n+1),format='csr')
    source=D(2*a*d/e)@(2*f+D(L)@y)
    qt=D(1/m.Af)@(m.grad@W-D(1/m.dy)@avg.T@D(m.vol)@source)
    C=W-D(K)@X
    rhs=[S+D(K*om)@Y,D(m.A)@(m.div@qt-D(m.B)@C)]
    ell=avg@qt
    rhs.extend(pick@v for v in [
        D(om)@f-D(L)@ell,-D(om)@g,
        D(om)@y-ell+D(Hll)@f+D(Hrl)@X,-D(om)@z-D(Hll)@g+D(Hrl)@Y,
        D(om)@Y+D(A)@P,-D(om)@X+D(A)@Q,
        D(om)@Q-D(Hrr)@X-D(Hrl)@f+D(L*a/r**4)@C,
        -D(om)@P-D(Hrr)@Y+D(Hrl)@g-D(L*om/(a*m.A))@S])
    gen=sp.vstack(rhs,format='csc')
    solve=splu((units-.5*dt*gen).tocsc()).solve
    state=slots[7].T@m.P[idx]
    rows=[]
    for i in range(round(stop/dt)+1):
        if i%round(8/dt)==0:rows.append(m.measure(i*dt,C@state,K*A*(P@state)))
        if i*dt<stop:state=2*solve(state)-state
    return rows

def energy_nodes(n):
    # Gaussian compression of -chi' by orthogonalising shifted Legendre polynomials
    x,b=roots_legendre(200)
    w=b*2/(1-x)**2*np.exp(-2/(1-x))
    Q=np.linalg.qr(np.sqrt(w)[:,None]*np.polynomial.legendre.legvander(x,n-1))[0]
    s,U=np.linalg.eigh(np.einsum('ki,k,kj->ij',Q,.5+.5*x,Q))
    return s,U[0]**2/np.e

def orbits(st,m,nE,density,nmax,nangle,degree):
    nR=round(3.97*density*m.N)
    ds=3.97/nR
    R=1.03+ds*(.5+np.arange(nR))
    R=R[strength(R)>1.e-18]
    s,b=energy_nodes(nE)
    s,b=np.tile(s,len(R)),np.tile(b,len(R))
    R=np.repeat(R,nE)
    a=st.ell(R)
    L=np.sqrt(a)
    dl=st.ell(R,1)
    def logamp(x):return np.log(strength(x)/(x*st.ell(x,1)))
    h=2e-6
    logder=(logamp(R+h)-logamp(R-h))/(2*h)
    Elog=st.mu(R)+.5*np.log1p(a/R**2)+width2*s
    def excess(r):return Elog-st.mu(r)-.5*np.log1p(a/r**2)
    def turn(outer):
        x,y=R,np.full_like(R,outer)
        assert np.all(excess(y)<0)
        for i in range(49):
            z=(x+y)/2
            mask=excess(z)>0
            x,y=np.where(mask,z,x),np.where(mask,y,z)
        return (x+y)/2
    lo,hi=turn(.5),turn(6.5)
    # half-cycle on endpoint grid. Endpoint limits from potential derivative.
    th=np.linspace(0,np.pi,nangle+1)
    dr=.5*(hi-lo)
    x=lo[:,None]+dr[:,None]*(1+np.cos(th))
    k,al=st.metric(x)
    E=np.exp(Elog)
    gamma=E[:,None]/al
    beta=-np.sqrt(np.maximum(0,-np.expm1(-2*(Elog[:,None]-st.mu(x)-.5*np.log1p(a[:,None]/x**2)))))
    beta[:,[0,-1]]=0
    q=dr[:,None]*np.sin(th)/np.maximum(-beta,1e-35)
    for i,y in [(0,hi),(-1,lo)]:
        q[:,i]=np.sqrt(dr/abs(st.mu(y,1)-a/y/(y*y+a)))
    q/=k*al
    Om=al*L[:,None]/(gamma*x*x)
    t=cumulative_simpson(q,x=th,axis=1,initial=0)
    phi=cumulative_simpson(q*Om,x=th,axis=1,initial=0)
    T=2*t[:,-1]
    om=2*phi[:,-1]/T
    wr=2*np.pi/T
    B=2*L*T*ds*b*strength(R)/R
    # Jacobian in (R,s); multiplier L for axial angular generator included
    LH=-L*B/width2
    LL=L*B*E*((1-s)**2*2*L/dl*logder+L/((R*R+a)*width2))
    q[:,[0,-1]]*=.5
    q*=2*np.pi/(nangle*T[:,None])
    v=gamma*beta*packet(x,m.carrier)
    rows=len(R)
    def shape(offset,p,size):
        # uniform cardinal basis, C on nodes, q_t on faces
        knots=np.arange(size+p+1)-(p+1)/2+offset
        return sp.csr_matrix(BSpline.design_matrix(x.ravel()*m.N,knots,p))
    if hasattr(m,'basis'):
        GN,HN=m.basis(x.ravel())
    else:
        GN=shape(1.,degree+1,len(m.dy))
        HN=shape(1.5,degree,len(m.r))
    blocks=[]
    for j in range(-nmax,nmax+1):
        freq=om+j*wr
        phase=freq[:,None]*t-phi
        sn=q*np.sin(phase)
        def integrate(basis,w):
            arr=sp.csr_matrix((w.ravel(),np.arange(w.size),np.arange(rows+1)*len(th)),shape=(rows,w.size))
            return arr@basis
        g=integrate(GN,q*np.cos(phase))
        h=integrate(HN,-sn*beta)
        blocks.append((g,h,freq,LH,freq*LH+LL,np.sum(sn*v,axis=1)))
    G,H,nu,lfh,force,seed=[(sp.vstack(v,format='csr') if i<2 else np.concatenate(v)) for i,v in enumerate(zip(*blocks))]
    # put nearby spatial stencils in adjacent rows
    sort=np.arange(len(nu)).reshape(-1,rows).T.ravel()
    return [v[sort] for v in (G,H,nu,lfh,force,seed)]

def warm_run(m,orb,dt,stop,free):
    G,H,nu,LH,F,seed=orb
    v=F*seed
    u=np.zeros_like(v)
    if free:LH,F=LH*0,F*0
    # canonical variables. Stage = arithmetic mean of endpoints.
    # Exact constant-field oscillator -> stage equations with modified half-step.
    h=dt/2
    phi=nu*h
    assert np.all(np.isfinite(phi))
    c=np.cos(phi)
    a=c*c
    b=c*np.sin(phi)
    l=h*c*np.sinc(phi/np.pi)*F
    FH=H@D(1/m.A)
    n=len(m.r)
    I=sp.eye(n)
    outH=D(1/m.vol)@H.T
    outG=D(1/m.dy)@G.T
    # u_m = a u+b v+l(cos(phi) H q_y - sin(phi) G q_t)/cos(phi)
    # v_m = a v-b u-l(cos(phi) G q_t + sin(phi) H q_y)/cos(phi)
    p=h*np.sin(phi)*np.sinc(phi/np.pi)*F
    block=sp.bmat([[I,h*(outH@D(LH-p)@FH-I),-h*outH@D(l)@G],
                   [h*D(m.A*m.B),I,-h*D(m.A)@m.div],
                   [-m.grad,outG@D(l)@FH,D(m.Af)-outG@D(p)@G]],format='csc')
    solver=splu(block).solve
    C,S=np.zeros(n),np.zeros(n)
    HG=outH.tocsr()
    GG=outG.tocsr()
    rows=[]
    for i in range(round(stop/dt)+1):
        if i%round(8/dt)==0:rows.append(m.measure(i*dt,C,HG@(v+LH*(FH@S))))
        if i*dt>=stop:break
        U,V=a*u+b*v,a*v-b*u
        mid=solver(np.concatenate((C-h*(HG@V),S,-(GG@U))))
        Cm,Sm,tm=mid[:n],mid[n:2*n],mid[2*n:]
        C,S=2*Cm-C,2*Sm-S
        if not free:
            Y,T=FH@Sm,G@tm
            U+=l*Y-p*T
            V-=l*T+p*Y
        u,v=2*U-u,2*V-v
    return rows
def stats(rows):
    x=np.array(rows)
    assert np.all(np.isfinite(x))
    x=x[x[:,0]>=1600]
    if len(x)<2:return {}
    t=x[:,0]
    y=np.log(abs(x[:,1:]))
    m,b=np.polyfit(t,y,1)
    return dict(slope=m.tolist(),gain=(y[-1]-y[0]).tolist(),flips=np.sum(x[1:,1:]*x[:-1,1:]<0,axis=0).tolist(),
                err=np.max(abs(y-t[:,None]*m-b),axis=0).tolist(),end=x[-1].tolist())
def run(N,kind='warm',dt=2,stop=8000,carrier=5,static=400,nE=5,density=3,nmax=6,nangle=96,degree=3,outer=5100):
    config=locals().copy()
    start=time.monotonic()
    star=None if kind=='cold' else Star(static)
    m=Mesh(N,metric0 if star is None else star.metric,carrier,outer)
    info=dict(config=config,rmax=m.r[-1],steps=int(stop/dt),point=m.r[m.rc])
    if star is None:rows=cold_run(m,dt,stop)
    else:
        info.update(star=star.info)
        orb=orbits(star,m,nE,density,nmax,nangle,degree)
        info.update(modes=len(orb[2]),nnz=orb[0].nnz+orb[1].nnz)
        rows=warm_run(m,orb,dt,stop,kind=='free')
    info.update(stats(rows))
    return info,np.array(rows)
def save(tag,info,x):
    print(tag,json.dumps(info),flush=True)
    np.savetxt('evidence/'+tag+'.csv',x,header='t curl shear projection point',fmt='%.15e')
    open('evidence/'+tag+'.json','w').write(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':
    save(sys.argv[1],*run(**json.loads(sys.argv[2])))
