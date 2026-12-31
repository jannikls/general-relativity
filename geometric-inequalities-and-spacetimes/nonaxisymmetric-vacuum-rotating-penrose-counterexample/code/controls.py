"""Independent families in cylindrical variables. Uses the Chebyshev library in wave.py."""
import numpy as np
from scipy.special import sph_harm_y,roots_legendre
from scipy.linalg import lu_solve
from numpy.polynomial import chebyshev as ch
from wave import Mesh,bump

class Sphere:
    def __init__(self,L,m,extra=0):
        self.L=L
        z,w=roots_legendre(L+4+extra)
        n=2*L+8+2*extra
        z,p=np.meshgrid(z,np.arange(n)*(2*np.pi/n),indexing='ij')
        z=z.ravel();p=p.ravel();self.w=np.repeat(w/(2*n),n)
        self.s=s=np.sqrt(1-z*z); self.z=z;self.p=p
        c,b=np.cos(p),np.sin(p)
        self.X=(c*s,c*z,-b);self.Ya=(b*s,b*z,c)
        y0=[];d0=[];h0=[];ls=[];js=[]
        for l in range(L+1):
            for j in range(0,l+1,m):
                if (l+j)%2:continue
                q,d,h=sph_harm_y(l,j,np.arccos(z),p,diff_n=2)
                for g in ([np.real,np.imag] if j else [np.real]):
                    F=np.sqrt((8 if j else 4)*np.pi)
                    Y=g(q)*F;D=g(d)*F;H=g(h)*F
                    y0.append(Y);ls.append(l);js.append(j)
                    d0.append([D[:,0],D[:,1]/s])
                    h0.append([H[:,0,0],(H[:,0,1]-z*D[:,1]/s)/s,-l*(l+1)*Y-H[:,0,0]])
        self.y=np.array(y0);self.D=np.array(d0).transpose(1,0,2).copy()
        self.H=np.array(h0).transpose(1,0,2).copy()
        self.l=np.array(ls);self.j=np.array(js); self.pr=self.y.T*self.w[:,None]
        self.even=np.array([i==0 or ls[i-1]!=l or js[i-1]!=j for i,(l,j) in enumerate(zip(ls,js))])
        self.ys=self.y[self.even];self.ps=self.pr[:,self.even]
        self.ls=self.l[self.even];self.js=self.j[self.even]

# Parameters (type, net J, distortion, optional half separation, boost or Brill amplitude)
configs={
    'spin':('p',.25,0.,0.,0.),
    'mixed':('p',.5,.055,0.,.018),
    'fast':('p',1.75,.10,0.,-.025),
    'highspin':('p',12.,.18,0.,.04),
    'binary':('b',.26,0.,.04,.18),
    'orbital':('b',.45,0.,.1,1.8),
    'close':('b',.48,0.,.004,.65),
    'tight':('b',.30,0.,.00015,1.10),
    'trumpet':('t',.4,.11,0.,0.),
    'triaxial':('t',1.5,.25,0.,0.),
    'hightrumpet':('t',7.,.45,0.,0.),
    'dilation':('t',0.,0.,0.,0.)
}

def geometry(C,A,t,der=False):
    kind,J,E,d,P=C
    r=np.exp(t);rt=np.exp(t/2); s,z,p=A.s,A.z,A.p
    zero=r*s*0
    if kind=='b':
        base=rt+zero; bt=rt/2+zero; du=zero;dv=zero
        K=[zero]*6
        for sign in [-1,1]:
            a=sign*d
            R=np.sqrt((r-a*A.X[0])**2+a*a*(1-A.X[0]**2))
            F=rt/(4*R);base=base+F
            if der:
                bt+=F*(.5-r*(r-a*A.X[0])/R**2)
                du=du+F*a*r*A.X[1]/R**2;dv=dv+F*a*r*A.X[2]/R**2
            n=[(r*(i==0)-a*A.X[i])/R for i in range(3)]
            S=(J-2*d*P)/2
            # z_hat cross n in the right-handed (r,theta,phi) frame
            W=[-s*n[2],-z*n[2],z*n[1]+s*n[0]]
            V=[sign*P*y for y in A.Ya];pn=sign*P*r*A.Ya[0]/R
            for k,(i,j) in enumerate([(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]):
                K[k]=K[k]+1.5*r**3/R**2*(V[i]*n[j]+V[j]*n[i]-pn*((i==j)-n[i]*n[j]))+3*S*(r/R)**3*(W[i]*n[j]+W[j]*n[i])
        return base,bt,du,dv,K
    C0=3*np.sqrt(3)/4 if kind=='t' else 0
    a=0 if kind=='t' else .5
    R=2*C0+zero; U=zero; V=3*J*s+zero; A1=zero; A2=zero
    if E:
        if kind=='p':
            # Real polar m=2,3 packets. Divergence solved algebraically.
            for j,amp in [(2,E),(3,-.67*E)]:
                l=j*(j+1);f,fp,fpp=bump(t+.3)
                Y=s**j*np.sin(j*p); g=j*z/s*Y; h=j*s**(j-1)*np.cos(j*p)
                a1=(j*((j-1)*z*z/s**2-1)+l/2)*Y; a2=(j-1)*z/s*h
                R=R+amp*f*Y;U=U+amp*fp*g/l;V=V+amp*fp*h/l
                fac=-2*amp*(.5*f-fpp/l)/(l-2)
                A1=A1+fac*a1; A2=A2+fac*a2
        else:
            # Magnetic l=3, m=2. Y=cos(theta)*sin(theta)^2*cos(2phi).
            f,fp,_=bump(t+2)
            g=s*(3*z*z-1)*np.cos(2*p);h=-2*z*s*np.sin(2*p)
            h1=(z*(9*z*z-7)+6*z*s*s)*np.cos(2*p)
            h2=-2*(2*z*z-1)*np.sin(2*p)
            U=U-E*f*h;V=V+E*f*g
            A1=A1-E*fp*h2/5;A2=A2+E*fp*h1/5
    return rt+a/rt,(rt-a/rt)/2,zero,zero,[R,U,V,-R/2+A1,A2,-R/2-A1]

def data(C,A,M):
    t=M.t[:,None];x=M.x[:,None];T=M.edges[-1]
    bg,_,_,_,K=geometry(C,A,t)
    norm=lambda K:sum((1 if j in (0,3,5) else 2)*v**2 for j,v in enumerate(K))
    K2=norm(K);del K
    tf=T-np.log(np.maximum(x,1e-10))
    far,_,_,_,K=geometry(C,A,tf)
    ff=far*np.sqrt(np.maximum(x,1e-10))
    if C[0]=='p' and C[4]:
        f,_,fpp=bump(t-2);q=C[4]*f*A.s**2
        qt=C[4]*(fpp*A.s**2+2*f*(2*A.z**2-1))/4
        qp=-np.expm1(2*q)/A.s**2
    else: qt=qp=0.
    return bg,K2,ff,norm(K),qt,qp

def horizon(C,A,M,c):
    # Interpolate radial coefficients at the current, generally nonspherical graph.
    Y,D,H=A.y,A.D,A.H
    den=1+A.l*(A.l+1)
    h=np.zeros(len(Y));h[0]= -1. if C[0]=='t' else np.log(.5)
    blocks=c.reshape(M.nb,M.N,-1)
    curves=[]
    for i,(a,b) in enumerate(zip(M.edges,M.edges[1:])):
        V=ch.chebvander((M.dom[i][0]*2-a-b)/(b-a),M.n)
        curves.append(np.linalg.solve(V,M.dom[i][1]@blocks[i]))
    for it in range(260):
        t=h@Y;g,j=h@D;u,v,w=h@H; W=np.sqrt(1+g*g+j*j)
        bg,bt,du,dv,K=geometry(C,A,t,True)
        y=np.zeros((len(t),c.shape[1]));yt=y.copy()
        for i,(a,b) in enumerate(zip(M.edges,M.edges[1:])):
            mask=(t>=a)&(t<b)
            if np.any(mask):
                x=(2*t[mask]-a-b)/(b-a)
                y[mask]=ch.chebval(x,curves[i]).T
                yt[mask]=ch.chebval(x,ch.chebder(curves[i],scl=2/(b-a))).T
        val=bg+np.sum(y*A.ys.T,axis=1)
        vt=bt+np.sum(yt*A.ys.T,axis=1)
        theta=du+np.sum(y*D[0,A.even].T,axis=1);phi=dv+np.sum(y*D[1,A.even].T,axis=1)
        R,B,C1,X,Z,Y1=K
        nn=(R-2*g*B-2*j*C1+g*g*X+2*g*j*Z+j*j*Y1)/W**2
        mean=-u-w+(g*g*u+2*g*j*v+j*j*w)/W**2+4*(vt-g*theta-j*phi)/val
        E=mean-nn*W/val**4
        err=E@A.pr
        if np.max(abs(err))<3.e-13:break
        h-=.85*err/den
    if C[0]=='p': assert t.max()<2
    if C[0]=='b': assert np.exp(t.min())>C[3]
    area=(val**4*W)@A.w/4
    return area,np.min(np.exp(t)),np.max(np.exp(t)),np.max(abs(E)),np.max(abs(err)),it+1

def solve(name,n,L):
    C=configs[name];kind,J,E,d,P=C;tr=kind=='t'
    m=1 if kind=='p' and E else 2
    A=Sphere(L,m)
    if kind=='p':
        edges=[-11,-7,-4,-2,-.3,-.255,-.12,.25,.7,1.15,1.52,1.655,1.7,2,2.045,2.18,2.55,3,3.45,3.82,3.955,4] if E else [-11,-8,-5,-3,-1,1,3,4]
    elif tr:
        edges=[-16,-11,-7,-4,-2,-1.955,-1.82,-1.45,-1,-.55,-.18,-.045,0,2,4]
    else:
        edges=sorted([-13,-9,-1,1,3,4]+[np.log(d)+s for s in [-2,-.8,-.25,0,.25,.8,2]])
    M=Mesh(n,edges)
    bg,K2,ff,Kf,qt,qp=data(C,A,M)
    size=len(M.t); x=M.x[:,None]
    y=np.zeros((M.nb*M.N,len(A.ls)))
    if tr:y[:size,0]=1.25/np.sqrt(1+np.exp(M.t))
    ls=set(A.ls);vs=0
    for it in range(80):
        val=bg+y[:size]@A.ys
        if it in (0,4,10,20) or (tr and it<9):
            pot=(7/8*K2/val**8)@A.w
            fac={l:M.matrices(l,0 if tr else l+.5,pot) for l in ls}
        rhs=K2/(8*val**7)+qt*val
        if E and kind=='p':rhs+=qp*((y[:size]*A.js**2)@A.ys)
        far=ff+x*(y[size:]@A.ys)
        F=M.rhs(np.vstack([rhs@A.ps+pot[:,None]*y[:size],(x**3*Kf/(8*far**7))@A.ps]))
        if tr:F[0,0]=-.5*np.exp(edges[0]/2)
        c=np.empty_like(y)
        for l in ls:
            mask=A.ls==l;c[:,mask]=lu_solve(fac[l],F[:,mask])
        yn,_,_=M.evaluate(c);step=np.max(abs(yn-y))
        y=(.5*y+.5*yn) if tr and it<5 else yn
        if step<8.e-14:break
    if step>1e-11: raise ArithmeticError((name,step))
    mass=(0 if tr else 1)+2*np.exp(edges[-1]/2)*y[-1,0]
    del fac,bg,K2,val,ff,Kf,qt,qp,rhs,far
    B=Sphere(L,m,3)
    area,rmin,rmax,exp,proj,hits=horizon(C,B,M,c)
    Q=4*area*(mass**2-area)/J**2 if J else np.nan
    test=Mesh(n,edges,True);bg,K2,ff,Kf,qt,qp=data(C,B,test)
    y,_,dd=test.evaluate(c);N=len(test.t)
    val=bg+y[:N]@B.ys
    rr=((-dd[:N]+(B.ls+.5)**2*y[:N])@B.ys-K2/(8*val**7)-qt*val-qp*((y[:N]*B.js**2)@B.ys))
    x=test.x[:,None];dy=test.evaluate(c)[1][N:]
    rf=((-x*x*dd[N:]-2*x*dy+B.ls*(B.ls+1)*y[N:])@B.ys-x**3*Kf/(8*(ff+x*(y[N:]@B.ys))**7))
    print(name,n,L,it+1,step,mass,J,area,Q,max(np.max(abs(rr)),np.max(abs(rf))),rmin,rmax,exp,proj,hits,sep=',',flush=True)
if __name__=='__main__':
    import sys
    print('case,N,L,it,step,M,J,Area16,Q,Ham,rmin,rmax,exp,exp_projected,ah_it')
    for s in sys.argv[1:]:
        name,n,l=s.split(',')
        solve(name,int(n),int(l))
