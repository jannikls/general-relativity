# 2nd-order ECO time-domain evolution on outgoing-null slices (u; r* inner, y=2/r outer to scri). M=1
import numpy as np, pickle, sympy as sp, sys, json, time
from scipy.special import lambertw
def setup(eps,NE=16,h=4.0,NO=20,yc=0.4,outer=(0,.02,.05,.1,.2,.4)):
    x0=2*(1+eps)+2*np.log(eps); rc=2/yc; xm=rc+2*np.log(rc/2-1)
    ne=max(1,int(np.ceil((xm-x0)/h))); xe=np.linspace(x0,xm,ne+1)
    def cheb(n):
        x=-np.cos(np.pi*np.arange(n+1)/n); c=np.ones(n+1);c[0]=c[-1]=2; c*=(-1.)**np.arange(n+1)
        X=np.tile(x,(n+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(n+1)); D-=np.diag(D.sum(1)); 
        # integration matrix from x[0]: invert D with row0 -> value 0
        A=D.copy(); A[0]=0;A[0,0]=1; B=np.linalg.inv(A); B[:,0]=0; return x,D,B
    xi,Di,Bi=cheb(NE); xo,Do,Bo=cheb(NO)
    he=(xe[1]-xe[0])/2; X=xe[:-1,None]+he*(xi+1)      # inner nodes
    w=np.exp(X/2-1); w=np.where(w<1e-12,w-w*w,np.real(lambertw(w))); fI=w/(1+w); yI=1/(1+w)
    oe=np.array(outer[::-1]); Y=np.array([a+(b-a)/2*(xo+1) for a,b in zip(oe[:-1],oe[1:])])  # decreasing y: from yc to 0
    hy=np.array([(b-a)/2 for a,b in zip(oe[:-1],oe[1:])])
    return dict(wk=0,x0=x0,X=X,fI=fI,yI=yI,he=he,Di=Di,Bi=Bi,Y=Y,hy=hy,Do=Do,Bo=Bo)
def Vh(l,y): # V/(y^2 f)
    la=(l-1)*(l+2)/2; return 2*(8*la*la*(la+1)+12*la*la*y+18*la*y*y+9*y**3)/(8*(2*la+3*y)**2)
_y=sp.Symbol('y')
def Vfuncs(l):
    V=(_y**2*(1-_y)*sp.nsimplify(Vh(l,_y))); Vx=sp.simplify(-_y**2*(1-_y)/2*sp.diff(V,_y)); Vxx=sp.simplify(-_y**2*(1-_y)/2*sp.diff(Vx,_y))
    q=_y**2*(1-_y); L=lambda e: sp.lambdify(_y,sp.cancel(sp.together(e/q)),'numpy')
    return L(V),L(Vx),L(Vxx)     # all divided by y^2 f
def load_src():
    Sx,Qr=pickle.load(open('Schi.pkl','rb')); rs=sp.Symbol('r'); out=[]
    for m,e in Sx.items():
        ix=[i for i,k in enumerate(m) for _ in range(k)]; pw=sum((i-7+1) for i in ix if i>=8)
        ex=sp.cancel(sp.together(sp.sympify(e).subs(rs,2/_y)*_y**pw/(_y**2*(1-_y)))); out.append((ix,sp.lambdify(_y,ex,'numpy')))
    return out
def run(eps,R2,R4,T,dt=0.04,mode='gr',xc=12.,wd=3.,w0=0.37,NE=16,h=4.0,NO=20,every=5,rawdir=False,data=None,outer=(0,.02,.05,.1,.2,.4)):
    g=setup(eps,NE,h,NO,outer=outer); yI,fI,Y=g['yI'],g['fI'],g['Y']; fO=1-Y; q=yI**2*fI
    V2,V2x,V2xx=Vfuncs(2); V4,_,_=Vfuncs(4); full=lambda F,y:F(y)*np.ones_like(y)
    a2,a2x,a2xx,a4=[full(F,yI) for F in (V2,V2x,V2xx,V4)]; b2,b2x,b2xx,b4=[full(F,Y) for F in (V2,V2x,V2xx,V4)]
    src=load_src(); cI=[(ix,F(yI)*np.ones_like(yI)) for ix,F in src]; cO=[(ix,F(Y)*np.ones_like(Y)) for ix,F in src]
    Di,Bi,Do,Bo=g['Di']/g['he'],g['Bi']*g['he'],g['Do'],g['Bo']; hy=g['hy'][:,None]
    dI=lambda F:F@Di.T
    dO=lambda F:(F@Do.T)/hy
    # note outer elements run in y from small to large inside each element; order elements yc->0; node index reversed: integrate from yc side
    def iI(F,v0):
        P=F@Bi.T; c=np.concatenate([[0],np.cumsum(P[:,-1])]); return v0+c[:-1,None]+P, v0+c[-1]
    def iO(F,v0): # integral from y=yc (node 0 of element 0) down to y ; hy<0
        P=(F@Bo.T)*hy; c=np.concatenate([[0],np.cumsum(P[:,-1])]); return v0+c[:-1,None]+P
    r1=lambda z:z
    def linjets(ps0,ph,p):
        psI,e=iI(ph,ps0); psO=iO(-2*p/fO,e); return psI,psO
    def rhs(st):
        ps0,ph,p,ch0,cp,cq=st
        psI,psO=linjets(ps0,ph,p); chI,chO=linjets(ch0,cp,cq)
        W1=ph/2; dph=dI(ph); W2=dph/4; W3=dI(W2)/2
        Vps=q*a2*psI
        U1I,e=iI(-.5*q*a2*psI,R2*W1[0,0]); U1O=iO(b2*psO,e)
        u20=R2*(W2[0,0]-Vps[0,0]/4)+Vps[0,0]/4
        U2I,e=iI(-.5*q*(a2*U1I-.5*a2x*psI),u20); U2O=iO(b2*U1O-.5*b2x*psO,e)
        dVps=dI(Vps)
        u30=R2*.25*(.5*dI(dph)[0,0]-.5*dVps[0,0])+.25*(1-R2)*(q[0,0]*a2[0,0]*.5*(1+R2)*ph[0,0])+.25*q[0,0]*(a2[0,0]*U1I[0,0]-.5*a2x[0,0]*psI[0,0])
        U3I,e=iI(-.5*q*(.25*a2xx*psI-a2x*U1I+a2*U2I),u30); U3O=iO(b2*U2O-b2x*U1O+.25*b2xx*psO,e)
        w1=p/2; w2=-(fO/4)*(2*w1+Y*dO(w1)); w3=-(fO/4)*(3*w2+Y*dO(w2))
        JI={0:psI,1:U1I,2:U2I,3:U3I,8:W1/yI**2,9:W2/yI**3,10:W3/yI**4}; JO={0:psO,1:U1O,2:U2O,3:U3O,8:w1,9:w2,10:w3}
        SI=sum(c*JI[ix[0]]*JI[ix[1]] for ix,c in cI); SO=sum(c*JO[ix[0]]*JO[ix[1]] for ix,c in cO)
        if mode=='control':    # source WITHOUT the f-suppression: S = W1^2/r^2-type, not vanishing at horizon
            SI=(yI**2*(W1)**2)/q; SO=Y**4*w1*w1/fO
        dphn=.5*dph-.5*q*a2*psI; dcp=.5*dI(cp)-.5*q*(a4*chI+SI)
        dp=-.25*fO*(2*Y*p+Y**2*dO(p))-.5*fO*b2*psO; dcq=-.25*fO*(2*Y*cq+Y**2*dO(cq))-.5*fO*(b4*chO+SO)
        # inflow boundary: right end of each element = left value of next (information moves inward)
        dphn[:-1,-1]=dphn[1:,0]; dcp[:-1,-1]=dcp[1:,0]
        yc2=Y[0,0]**2; dp[:-1,-1]=dp[1:,0]; dcq[:-1,-1]=dcq[1:,0]
        dphn[-1,-1]=yc2*dp[0,0]; dcp[-1,-1]=yc2*dcq[0,0]
        out=(.5*(1+R2)*ph[0,0],dphn,dp,.5*(1+R4)*cp[0,0],dcp,dcq)
        obs=(psO[-1,-1],U1O[-1,-1],U2O[-1,-1],chO[-1,-1],ph[0,0]/2,cp[0,0]/2)
        return out,obs
    rI=2/yI; X=g['X']; with_y=np.where(Y>0,Y,1); xO=np.where(Y>0,2/with_y+2*np.log(np.maximum(1/with_y-1,1e-300)),1e9)
    amp=lambda x: np.exp(-(x-xc)**2/(2*wd**2))*np.exp(-1j*w0*2*0.5*(x-xc))
    if data is None: ph=amp(X); p=np.where(Y>0,amp(xO)/with_y**2,0)
    else:   # truncated 220 QNM: psi=e^{-iwu}(1-y)^{-4iw}g(y); phi=d_x psi|_u ; taper in x at data['xt'] width data['wt']
        z=np.load('qnm220.npz'); cf=z['c']; wq=complex(z['w']); from numpy.polynomial import chebyshev as C_
        E=lambda y:(1-y)*2*C_.chebval(2*y-1,C_.chebder(cf))+4j*wq*C_.chebval(2*y-1,cf)      # E g = f g' -4 s g, s=-iw
        tp=lambda x:0.5*(1+np.tanh((x-data['xt'])/data['wt']))
        A0=data.get('A',1.); tpp=lambda x:0.5/data['wt']/np.cosh(np.clip((x-data['xt'])/data['wt'],-300,300))**2; gg=lambda y:C_.chebval(2*y-1,cf)
        PI=np.exp(-4j*wq*np.log(fI)); PO=np.exp(-4j*wq*np.log(1-Y))
        ph=A0*PI*(-(yI**2/2)*E(yI)*tp(X)+gg(yI)*tpp(X)); p=A0*PO*(-.5*E(Y)*tp(xO)+np.where(Y>0,gg(Y)*tpp(xO)/with_y**2,0))
    st=[0j,ph.astype(complex),p.astype(complex),0j,np.zeros_like(X,dtype=complex),np.zeros_like(Y,dtype=complex)]
    ns=int(round(T/dt)); rec=[]; ax=lambda s,k,a:[s_+a*k_ for s_,k_ in zip(s,k)]
    Eh=0.;mem=0j
    for n in range(ns+1):
        k1,o=rhs(st)
        if n%every==0: rec.append((n*dt,)+o)
        k2,_=rhs(ax(st,k1,dt/2)); k3,_=rhs(ax(st,k2,dt/2)); k4,_=rhs(ax(st,k3,dt))
        st=[s+dt/6*(a+2*b+2*c+d) for s,a,b,c,d in zip(st,k1,k2,k3,k4)]
    return np.array(rec),g
CN=np.sqrt(360)/12*(15/(32*np.pi))/(3/16*np.sqrt(35/(2*np.pi)))
def strain44(rec):
    u=rec[:,0].real; ps,d1,d2,ch=rec[:,1],rec[:,2],rec[:,3],rec[:,4]
    I=np.concatenate([[0],np.cumsum((d1[1:]**2+d1[:-1]**2)/2*np.diff(u))]); # trapezoid; refined below
    from scipy.interpolate import CubicSpline
    c=CubicSpline(u,d1**2); I=c.antiderivative()(u)
    return u,ps,CN*(ch+11/120*2*ps*d1+d1**2/1080-(2*d1**2+2*ps*d2)/45-2*d1*d2/1620+I/180)
if __name__=='__main__':
    a=json.loads(sys.argv[1]); t0=time.time(); tag=a.pop('tag'); cplx=lambda z: complex(*z) if isinstance(z,list) else z
    a['R2']=cplx(a['R2']);a['R4']=cplx(a['R4']); rec,g=run(**a); np.save(tag+'.npy',rec); print(tag,'done',round(time.time()-t0,1),'finite',np.isfinite(rec).all(),flush=True)
