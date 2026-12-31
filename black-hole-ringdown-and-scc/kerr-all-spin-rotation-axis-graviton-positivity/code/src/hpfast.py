# independent high-precision check (python-flint, ~400 bit) of: (i) exact factorisation, (ii) 1/T = 1 + e^X |C|/(2w) with C = Wronskian on r=1+i tau, (iii) master inequality
import sys
from flint import arb,acb,ctx,arb_mat
I=acb(0,1)
def mid(z):return acb(z.real.mid(),z.imag.mid())
def angE(a,w,m,l,s=2,n=40):
    c=a*w;j0=max(s,abs(m));Bc=lambda j:((arb(j*j-m*m)*(j*j-s*s))/(arb(j*j)*(4*j*j-1))).sqrt() if j>j0 else arb(0);Ac=lambda j:-arb(m*s)/(j*(j+1));M=arb_mat(n,n)
    for i in range(n):
        j=j0+i;M[i,i]=arb(j*(j+1))-c*c*(Ac(j)**2+Bc(j)**2+Bc(j+1)**2)+2*c*s*Ac(j)
        if i+1<n:M[i,i+1]=M[i+1,i]=-c*c*Bc(j+1)*(Ac(j)+Ac(j+1))+2*c*s*Bc(j+1)
        if i+2<n:M[i,i+2]=M[i+2,i]=-c*c*Bc(j+1)*Bc(j+2)
    ev=sorted((e.real.mid() for e in M.eig()),key=float);return arb(ev[l-j0])
class Rad:
    def __init__(S,a,w,m,Q,s):
        S.a,S.w,S.m,S.Q,S.s=a,w,m,Q,s;S.d=(1-a*a).sqrt();S.rp=1+S.d;S.rm=1-S.d
        # numerator N(r) of qhat = N/Delta^2 as polynomial in r
        K=[w*a*a-a*m,arb(0),w];D=[a*a,arb(-2),arb(1)];N=[acb(0)]*5;is_=I*s
        for i in range(3):
            for j in range(3):N[i+j]-=K[i]*K[j]
            N[i]+=Q*D[i];N[i+1]+=2*is_*K[i]-4*is_*w*D[i];N[i]-=2*is_*K[i]
        N[0]+=(s*s-1)*S.d**2;S.N=N;S.D2=[a**4,-4*a*a,4+2*a*a,arb(-4),arb(1)]
    def shift(S,P,r):
        P=[acb(x) for x in P];n=len(P)
        for i in range(n):
            for j in range(n-2,i-1,-1):P[j]+=r*P[j+1]
        return P
    def step(S,r,t,y,NT):
        A=S.shift(S.D2,r);B=S.shift(S.N,r);tp=acb(1);iA=1/A[0]
        for j in range(5):A[j]=mid(A[j]*tp*iA);B[j]=mid(B[j]*tp*t*t*iA);tp*=t
        c=[y[0],y[1]*t]
        for n in range(NT):
            u=acb(0)
            for j in range(5):
                if n-j>=0:u+=B[j]*c[n-j]
                if j and n+2-j>=2:u-=A[j]*((n+2-j)*(n+1-j))*c[n+2-j]
            c.append(mid(u/((n+2)*(n+1))))
        s0=acb(0);s1=acb(0)
        for n in range(len(c)-1,-1,-1):s0+=c[n];s1+=n*c[n]
        return [mid(s0),mid(s1/t)]
    def march(S,r0,rEnd,y,NT):
        r=r0;L=float(abs(rEnd-r0).mid());u=(rEnd-r0)/abs(rEnd-r0);x=0.
        while x<L:
            h=0.17*min(float(abs(r-S.rp).mid()),float(abs(r-S.rm).mid()));k=float((abs(S.shift(S.N,r)[0])).mid())**.5/float((abs((r-S.rp)*(r-S.rm))).mid());h=min(h,10/k)
            if x+h>L:t=rEnd-r;x=L
            else:t=u*arb(h);x+=h
            y=S.step(r,mid(t),y,NT);r=mid(r+t)
        return y
    def inf(S,r):   # recessive series y ~ e^{iwr} r^{2iw-s} sum c_k r^-k,  normalised without e^{iwr} for scaling
        w=S.w;e=2*I*w-S.s;c=[acb(1)];N=S.N;D=S.D2;res=acb(1);dr=acb(e)/r;last=None;ir=1/acb(r);p=ir
        # (D2)(y''/y-structure): sum over k:  D2*( -w^2 +2iw n/r + n(n-1)/r^2 ) - N = 0 with n=e-k
        for k in range(1,400):
            t=acb(0)
            for kk in range(max(0,k-5),k):
                n=e-kk
                # coefficient of r^{4+..}: overall order index: r^{4-k-1+...}; collect j from D index (power 4-j)
                for j in range(5):
                    q=k+1-kk-j
                    if q==0:t+=c[kk]*(-w*w*D[4-j]-N[4-j])
                    elif q==1:t+=c[kk]*D[4-j]*2*I*w*n
                    elif q==2:t+=c[kk]*D[4-j]*n*(n-1)
            n=e-k;lead=-w*w*D[3]-N[3]+2*I*w*n # q for kk=k : j=1 ->0, j=0 ->1
            ck=mid(-t/lead);c.append(ck);T=ck*p;res+=T;dr+=(e-k)*T*ir;p*=ir;sz=float(abs(T).mid())
            if sz<1e-52:break
            if last and sz>last*1e3:raise ValueError('asym')
            last=sz
        else:raise ValueError('asym')
        f=(e*acb(r).log()).exp();return [mid(f*res),mid(f*(I*w*res+dr))]
    def frob(S,sg,kind,x):   # exponent of y: 1/2 -+ (s/2+ i nu)  ; kind0: ingoing(-nu) for R~D^-s; returns y,y'
        rh=S.rp if sg>0 else S.rm;Dl=2*sg*S.d;k0=S.w*(rh*rh+S.a**2)-S.a*S.m;nu=I*k0/Dl;s=S.s
        mu=(acb(1-s)/2-nu) if kind==0 else (acb(1+s)/2+nu);A=S.shift(S.D2,rh);B=S.shift(S.N,rh)  # A = Dl^2 x^2+2Dl x^3+x^4
        c=[acb(1)];s0=acb(1);s1=acb(mu)
        for n in range(1,500):
            z=mu+n;t=acb(0)
            for j in range(1,5):
                if n-j>=0:
                    zz=z-j;t+=c[n-j]*x**j*(B[j]-(A[j+2] if j+2<5 else 0)*zz*(zz-1))
            cn=mid(t/(A[2]*z*(z-1)-B[0]));c.append(cn);s0+=cn;s1+=z*cn
            if n>10 and float(abs(cn).mid())*n*n<1e-60:break
        ax=abs(x);ph=((mu)*acb(ax).log()).exp();return [mid(ph*s0),mid(ph*s1/x)]
det=lambda f,g:f[0]*g[1]-f[1]*g[0]
def mode(t):
    a_,m,l,w_=t;ctx.prec=int(__import__("os").environ["BITS"]);a=arb(a_);w=arb(w_);E=angE(a,w,m,l);Q=(E+a*a*w*w-2*a*w*m).mid();Q=arb(Q);S=Rad(a,w,m,Q,2);Sm=Rad(a,w,m,Q,-2);d=S.d;NT=80
    Kp=w*(S.rp**2+a*a)-a*m;Km=w*(S.rm**2+a*a)-a*m;D2=4*d*d;aw=a*w
    C2=(Q*Q+4*aw*(m-aw))*((Q-2)**2+36*aw*(m-aw))+(2*Q-1)*48*aw*(2*aw-m)+144*w*w*d*d
    Fi=lambda K:1/(K*(4*K*K+D2));Fo=lambda K:16*K*(D2+K*K)*(D2+4*K*K)/(D2*D2*C2)
    # interior amplitudes (a=D^s R normalisation: a = y D^{(s-1)/2}); use unit |x|-power normalised a: y ~ |x|^{..}|Dl|^{(1-s)/2}..., both horizons |Dl| equal -> cancels for ratios
    xm=-d
    f0,f1=S.frob(1,0,xm),S.frob(1,1,xm);h0,h1=S.frob(-1,0,-xm),S.frob(-1,1,-xm);dh=det(h0,h1);Ai=det(f0,h1)/dh;Ao=det(f1,h1)/dh;Bo=det(h0,f1)/dh
    Po=abs(Fi(Km)/Fo(Kp)*abs(Ao)**2);Pi=abs(Fi(Km)/Fi(Kp)*abs(Ai)**2);X=arb.pi()*Kp/d;Y=arb.pi()*abs(Km)/d;p=Km/(2*S.rm);n=min(Po,Pi,key=lambda z:float(z.mid()));nY=1/((2*Y).exp()-1)
    # exterior
    R=max(30.,(0.5*abs(float(Q.mid()))+75)/float(w.mid()));y=S.inf(arb(R));y=S.march(acb(R),acb(S.rp+d/2),y,NT);e0,e1=S.frob(1,0,d/2),S.frob(1,1,d/2);de=det(e0,e1);ci=det(y,e1)/de;co=det(e0,y)/de;rho=ci/co
    r2=abs(rho)**2*abs(Fi(Kp)/Fo(Kp));Gam=1-r2;nX=1/((2*X).exp()-1) if Kp>0 else arb(0);sgr=1
    # all-mode formula (bosons, K+>0)
    return float(Gam.mid()),float((abs(Km)/d*(n-nY)).mid()),float((abs(Km)/d*Gam*(n-nY)).mid())
