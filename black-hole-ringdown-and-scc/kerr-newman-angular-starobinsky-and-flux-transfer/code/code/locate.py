# double precision: weighted Hilbert-Schmidt norm of the physical first-order resolvent, m=0, eps=-1
import numpy as np, sys
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi
def ang(a,Q,w,ep=-1,n=70):
    D=1-Q*Q;be=2*Q*Q/D;b=2*Q/D;C=1.5/Q;z=a*w
    u,W=leggauss(2*n+20); s2=1-u*u
    P=np.array([eval_jacobi(j,1,1,u) for j in range(n)]);dP=np.array([(j+3)/2*eval_jacobi(j-1,2,2,u) if j else 0*u for j in range(n)])
    X=np.array([eval_jacobi(j,2,2,u) for j in range(n-1)])
    np_=np.sqrt((P*P*s2*W).sum(1));P/=np_[:,None];dP/=np_[:,None];X/=np.sqrt((X*X*s2*s2*W).sum(1))[:,None]
    App=(P*(s2*W*(-C-z*ep*b*u)))@P.T;Aqq=(X*(s2*s2*W*(C+z*ep*b*u)))@X.T
    Aqp=(X*(s2*s2*W))@(-dP+z*ep*(1+be)*P).T
    return np.linalg.eigvalsh(np.block([[App,Aqp.T],[Aqp,Aqq]]))
def lam(a,Q,w,l,br):  # l>=2 both branches, l=1 only br=-1
    e=ang(a,Q,w,n=max(60,int(2*l+30+2*abs(a*w)))); pos=np.sort(e[e>0]);neg=np.sort(-e[e<0])
    return pos[l-2] if br>0 else -neg[l-1]
def norm(a,Q,w,L,npts=1500):
    D=1-Q*Q;be=2*Q*Q/D;b=2*Q/D;C=1.5/Q;k=1-a*a-Q*Q;sk=np.sqrt(k);rp=1+sk;B=rp*rp+a*a;S0=a*a+Q*Q
    al=lambda r:b*w*(r-Q*Q)+1j*(C-L);ga=lambda r:b*w*(r-Q*Q)+1j*(C+L)
    De=lambda x:x*(x+2*sk)
    Kt=lambda x:-w*((rp+x)**2+a*a+be*De(x));h=lambda x:4*(x+sk)+2j*Kt(x)
    R=max(60.,(60+3*abs(L))/abs(w)); 
    # variables in y=ln x ; Y=(w, sqrt(De) s)
    def f(y,Y):
        x=np.exp(y);d=De(x);sd=np.sqrt(d);r=rp+x
        return [x*al(r)*Y[1]/sd, x*(-h(x)*Y[1]/d+ga(r)*Y[0]/sd+(x+sk)/d*Y[1])]
    y0=np.log(1e-6*sk);y1=np.log(R);ys=np.linspace(y0,y1,npts)
    s0=ga(rp)/h(0.);H=solve_ivp(f,(y0,y1),[1+0j,s0*np.sqrt(De(np.exp(y0)))],t_eval=ys,rtol=1e-9,atol=1e-300,method="DOP853").y
    # outgoing asymptotic via first-order recurrence
    ik=1j*w*(be+2);al1=b*w;al0=-b*w*Q*Q+1j*(C-L);g1=b*w;g0=-b*w*Q*Q+1j*(C+L);h2=-2j*w*(1+be);h1=4+4j*be*w;h0=-4-2j*w*(a*a+be*S0)
    p=4j*w;xs=[(1.,ik/al1)];l1=g1/ik
    WW,SS=1+0j,ik/al1;pw=1.;best=1e9
    def low(j):
        t=0
        if j>=2:t+=(-2*(p-j+1)+S0*ik+h0)*xs[j-2][1]
        if j>=3:t+=S0*(p-j+2)*xs[j-3][1]
        return t
    for j in range(1,60):
        rhsFirst=-((p-j+1)*xs[j-1][0]-al0*xs[j-1][1]);v0=l1*(p-j)-g0;v1=-l1*al0+(p-j-1)-2*ik+h1;r2=-low(j+1)
        det=ik*v1+al1*v0;c=(rhsFirst*v1+al1*r2)/det;s=(ik*r2-v0*rhsFirst)/det;xs.append((c,s));pw/=(rp+R);sz=abs(c*pw)+abs(s*pw)
        if sz>best and j>12:break
        best=sz;WW+=c*pw;SS+=s*pw
        if sz<1e-15:break
    if not (best<1e-8):
        raise AssertionError(('asymptotic series not converged',a,Q,w,L,best))
    O=solve_ivp(f,(y1,y0),[WW,SS/(rp+R)*np.sqrt(De(R))],t_eval=ys[::-1],rtol=1e-9,atol=1e-300,method="DOP853").y[:,::-1]
    x=np.exp(ys);d=De(x)
    wr=d**2*np.exp(0)*(np.abs(H[0]*O[1]-H[1]*O[0]))/np.sqrt(d); W0=np.median(wr[npts//2:]);spread=wr[npts//4:].std()/W0
    nH=d**1.5*(abs(H[0])**2+abs(H[1])**2);nO=d**1.5*(abs(O[0])**2+abs(O[1])**2)
    r=rp+x;wt=r**-2*(1+abs(w)*r)**-3.
    m=wt*x*np.gradient(ys);I=np.cumsum(m*nH)
    return np.sqrt(2*np.sum(m*nO*I))/W0,W0,spread,best,np.sqrt(D*B*(k+w*w*B*B))/(Q*abs(w))

def Nf(a,Q,w,l):
    b=2*Q/(1-Q*Q);C=1.5/Q;B=(a*b*w)**2;X=l*l-B;g=1/Q-2*Q
    return (l-C)**2*(X-C*C+2)**2-B*(X*X-(2*C*C-g*g)*X-g*(3/Q**2-2)*l+117/16/Q**4-3/Q**2-3)
if __name__=="__main__":
    import time
    t0=time.time(); mode=sys.argv[1]
    if mode=="low":
        for a,Q in [(0.5,0.5),(0.0,0.7),(0.9,0.1),(0.3,0.9),(0.7,0.7)]:
            for l,br in [(1,-1),(2,1),(2,-1),(3,1)]:
                print("low",a,Q,l,br,[(w,)+tuple(float("%.4g"%v) for v in (lambda n:(n[0],n[1]/n[4]))(norm(a,Q,w,lam(a,Q,w,l,br),900))) for w in (1e-1,1e-2,1e-3,1e-4)],flush=True)
    if mode=="N":
        rng=np.random.default_rng(3);mn=9e99;c=0
        for _ in range(1500):
            Q=rng.uniform(.05,.97);a=rng.uniform(0,np.sqrt(1-Q*Q));w=10**rng.uniform(-2,1.2)
            if a*w*2*Q/(1-Q*Q)>25: continue
            n=70;e=ang(a,Q,w,n=n);e=e[np.argsort(abs(e))][:30]
            v=Nf(a,Q,w,e)/(1+abs(e))**0;
            if v.min()<mn:
                print("record",repr(float(a)),repr(float(Q)),repr(float(w)),repr(float(e[v.argmin()])),repr(float(v.min())),flush=True)
            mn=min(mn,v.min());c+=len(e)
        print("N on spectrum: count",c,"min",mn,time.time()-t0)
    if mode=="high":
        a,Q=float(sys.argv[2]),float(sys.argv[3])
        for l in (2,4,8,16):
            for br in (1,-1):
                best=(0,)
                for x in np.concatenate([np.linspace(.08,.4,17),[.5,.8]]):
                    w=x*(l+.5);v=norm(a,Q,w,lam(a,Q,w,l,br),700)
                    if v[2]>1e-4: print("  warn",l,br,w,v[2])
                    if v[0]>best[0]: best=(v[0],w,v[1]/v[4])
                print("high",a,Q,l,br,"sup HS %.4g at w=%.3g (w/(l+.5)=%.3f)"%(best[0],best[1],best[1]/(l+.5)),"%.0fs"%(time.time()-t0),flush=True)
