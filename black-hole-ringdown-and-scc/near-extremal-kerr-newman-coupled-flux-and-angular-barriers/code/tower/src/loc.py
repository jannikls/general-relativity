if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
# High-precision (python-flint, midpoint-recentred: a check, not an enclosure) LOCAL inner-horizon flux of the exact coupled KN system.
# Gamma_D(theta)=(p/w) dens[D J^-1], Gamma_U(theta)=(q/w) dens[U J^-1];  E(theta)=p[Gamma_D-(1+n(p))Gamma_U]
import sys,math
from flint import acb, arb, acb_mat, ctx, fmpq
BITS=int(__import__('os').environ.get('BITS','448'))
ctx.prec=BITS
I=acb(0,1)
def mid(M): return acb_mat(M.nrows(),M.ncols(),[acb(z.real.mid(),z.imag.mid()) for z in M.entries()])
def solve_all(d,al,m,s,hi=3,NT=int(__import__('os').environ.get('NT','84'))):
    d=arb(d);a=arb(al)*d;Q2=1-d*d-a*a;w=arb(s)*d
    L1=list(range(max(1,abs(m)),hi+1));L2=list(range(max(2,abs(m)),hi+1));n1,n2=len(L1),len(L2);nc=n1+n2
    def X(L,sp):
        M=acb_mat(len(L),len(L))
        for i,l in enumerate(L):
            M[i,i]=acb(arb(-m*sp)/(l*(l+1)))
            if i+1<len(L):
                k=l+1;b=(arb((k*k-m*m)*(k*k-sp*sp))/(4*k*k-1)).sqrt()/k;M[i,i+1]=b;M[i+1,i]=b
        return M
    X1,X2=X(L1,1),X(L2,2);La=acb_mat(n1,n2)
    for i,l in enumerate(L1):
        for j,k in enumerate(L2):
            if l==k: La[i,j]=arb((l-1)*(l+2)).sqrt()
    S=X1*La-La*X2; Lt,St=La.transpose(),S.transpose()
    def eye(n):
        E=acb_mat(n,n)
        for i in range(n):E[i,i]=1
        return E
    E1,E2=eye(n1),eye(n2)
    rp=1+d;rm=1-d;c=a*a+Q2;Ap=rp*rp+a*a;Am=rm*rm+a*a
    aw=acb(a*w);c3=3*I*a
    # hor: 0 ordinary, 1 regular branch, 2 singular branch (leading factor stripped)
    def run(A,K,B,Z,r0,h,hor):
        nq=A.ncols()
        D0=acb(0) if hor else (r0-rp)*(r0-rm);D1=2*r0-2
        g0=2*I*(w*(r0*r0+a*a)-a*m)+D1;g1=4*I*w*r0+2;g2=2*I*w
        rho=g0/D1 if hor==2 else acb(0)
        P1=(r0*E1-I*a*X1).inv();P2=(r0*E2-I*a*X2).inv();R1=(r0*E1+I*a*X1).inv();R2=(r0*E2+I*a*X2).inv()
        z1=acb_mat(n1,nq);z2=acb_mat(n2,nq)
        PA=PPA=PS=RS=RRS=z2;PK=PB=PPB=RK=RRK=z1;Bm=Bmm=PBm=PBmm=z1;Zm=Zmm=PZm=PZmm=z2
        sA,sK,sB,sZ=z2,z1,z1,z2;hp=acb(1)
        for n in range(NT):
            nn=acb(n)+rho
            PPAm,RRKm=PPA,RRK
            PA=P2*(A-PA);PPA=P2*(PA-PPA);PK=P1*(K-PK);RK=R1*(K-RK);RRK=R1*(RK-RRK)
            rb=La*A-S*(aw*A+c3*PA)+6*K-8*Q2*RK+4*Q2*(r0*RRK+RRKm)
            rz=St*(aw*K+c3*PK)-Lt*K+2*(r0*PPA+PPAm)-PA
            if hor==1 or (hor==2 and n>0):
                q=1/(D1*nn-g0)
                B=q*(rb+g1*Bm+g2*Bmm-3*(D1*PBm+PBmm)-(nn-1)*Bm);Z=q*(rz+g1*Zm+g2*Zmm-3*(D1*PZm+PZmm)-(nn-1)*Zm)
            PPBm,RRSm=PPB,RRS
            PB=P1*(B-PB);PPB=P1*(PB-PPB);PS=P2*(Z-PS);RS=R2*(Z-RS);RRS=R2*(RS-RRS)
            sA=sA+hp*A;sK=sK+hp*K;sB=sB+hp*B;sZ=sZ+hp*Z
            i1=1/(nn+1)
            An=i1*(Lt*B-St*(aw*B+c3*PB)+3*PA+6*Z-4*Q2*RS-4*Q2*(r0*RRS+RRSm))
            Kn=i1*(S*(aw*Z+c3*PS)-La*Z+3*PK+4*(r0*PPB+PPBm)-2*PB)
            if not hor:
                q=1/(D0*(n+1))
                Bn=q*(rb+g0*B+g1*Bm+g2*Bmm-3*(D0*PB+D1*PBm+PBmm)-D1*n*B-(n-1)*Bm)
                Zn=q*(rz+g0*Z+g1*Zm+g2*Zmm-3*(D0*PS+D1*PZm+PZmm)-D1*n*Z-(n-1)*Zm)
            Bmm,Bm,Zmm,Zm,PBmm,PBm,PZmm,PZm=Bm,B,Zm,Z,PBm,PB,PZm,PS
            A,K=An,Kn
            if not hor:B,Z=Bn,Zn
            hp=hp*h
        return mid(sA),mid(sK),mid(sB),mid(sZ)
    zero=lambda q:(acb_mat(n2,q),acb_mat(n1,q),acb_mat(n1,q),acb_mat(n2,q))
    def reg0():
        A,K,B,Z=zero(nc)
        for i in range(n2):A[i,i]=1
        for i in range(n1):K[i,n2+i]=1
        return A,K,B,Z
    def sing0():
        A,K,B,Z=zero(nc)
        for i in range(n1):B[i,i]=1
        for i in range(n2):Z[i,n1+i]=1
        return A,K,B,Z
    def stack(*Ys):
        F=acb_mat(2*nc,sum(Y[0].ncols() for Y in Ys));o=0
        for Y in Ys:
            q=Y[0].ncols()
            for k in range(q):
                row=0
                for M in Y:
                    for i in range(M.nrows()):F[row,o+k]=M[i,k];row+=1
            o+=q
        return F
    y0=arb(0.55)*d
    def regpart(Y,rh):
        F=stack(run(*reg0(),acb(rh),I*y0,1),run(*sing0(),acb(rh),I*y0,2))
        C=mid(F.solve(stack(Y)))
        R=acb_mat(nc,nc)
        for i in range(nc):
            for k in range(nc):R[i,k]=C[i,k]
        return R
    def across(Y):
        N=16
        for k in range(N):
            r=acb(rp-2*d*k/N)+I*y0;Y=run(*Y,r,acb(-2*d/N),0)
        return Y
    # regular solution: out to infinity and to r_-
    Yr=run(*reg0(),acb(rp),I*y0,1); Dm=regpart(across(Yr),rm)
    fw,fd=float(w),float(d);Yf=70/fw;yy=float(y0)
    ys=[y0];A,K,B,Z=Yr;r=acb(rp)+I*y0;cur=yy
    def step(cur):
        return min(0.38*cur,9/(2*fw+2*fw/(cur*cur+fd*fd)*0+2*abs(float(al)*m*fd-fw)/(cur*cur+fd*fd)*0+(4*fw+hi+3)/cur+2*fw))
    path=[]
    while cur<Yf:
        st=min(step(cur),Yf-cur);path.append((r,st));A,K,B,Z=run(A,K,B,Z,r,I*arb(st),0);r=r+I*arb(st);cur+=st
    # ingoing series at infinity
    N=70;ia=I*a;iw=1/(2*I*w);k0=w*a*a-a*m
    As,Ks,Bs,Zs=[],[],[],[]
    A0=acb_mat(n2,nc);K0=acb_mat(n1,nc)
    for i in range(n2):A0[i,i]=1
    for i in range(n1):K0[i,n2+i]=1
    XP1=[E1];XP2=[E2]
    for j in range(8):XP1.append(XP1[-1]*(ia*X1));XP2.append(XP2[-1]*(ia*X2))
    def pw(F_,n,XP,sg,cf,j0=0):
        o=acb_mat(XP[0].nrows(),nc)
        for j in range(j0,min(n,8)+1):o=o+(cf(j)*sg**j)*(XP[j]*F_[n-j])
        return o
    one=lambda j:acb(1);f2=lambda j:acb(2*j+1)
    for n in range(N):
        if n==0:An,Kn=A0,K0
        else:
            An=3*pw(As+[acb_mat(n2,nc)],n,XP2,1,one,1);Kn=3*pw(Ks+[acb_mat(n1,nc)],n,XP1,1,one,1)
            An=An+Lt*Bs[n-1]-aw*(St*Bs[n-1])+6*Zs[n-1];Kn=Kn-La*Zs[n-1]+aw*(S*Zs[n-1])
            if n>1:
                An=An-c3*(St*pw(Bs,n-2,XP1,1,one))+2*Q2*pw(Zs,n-2,XP2,-1,lambda j:acb(-4-2*j))
                Kn=Kn+c3*(S*pw(Zs,n-2,XP2,1,one))+2*pw(Bs,n-2,XP1,1,f2)
            An=(-1/acb(n))*An;Kn=(-1/acb(n))*Kn
        As.append(An);Ks.append(Kn)
        b=aw*(S*An)-La*An-6*Kn;z=Lt*Kn-aw*(St*Kn)
        if n>0:
            b=b+c3*(S*pw(As,n-1,XP2,1,one))-2*Q2*pw(Ks,n-1,XP1,-1,lambda j:acb(2*j-2))
            z=z-c3*(St*pw(Ks,n-1,XP1,1,one))-pw(As,n-1,XP2,1,f2)
        for F_,XP,wh in ((Bs,XP1,0),(Zs,XP2,1)):
            o=b if wh==0 else z
            for q in (1,2,3):
                k=n-q
                if k<0:break
                cf=acb((1-k)-2) if q==1 else (acb(-2*(1-k)+2)-2*I*k0 if q==2 else acb(c*(1-k)))
                c2=acb(3) if q==1 else (acb(-6) if q==2 else acb(3*c))
                o=o+cf*F_[k]+c2*pw(F_,k,XP,1,one)
            if wh==0:b=o
            else:z=o
        Bs.append(iw*b);Zs.append(iw*z)
    TA=acb_mat(n2,nc);TK=acb_mat(n1,nc);rn=r**3
    for n in range(N):TA=TA+rn*As[n];TK=TK+rn*Ks[n];rn=rn/r
    F=acb_mat(nc,nc);G=acb_mat(nc,nc)
    for k in range(nc):
        for i in range(n2):F[i,k]=TA[i,k];G[i,k]=A[i,k]
        for i in range(n1):F[n2+i,k]=TK[i,k];G[n2+i,k]=K[i,k]
    Ji=mid(F.solve(G).inv())
    # outgoing solution: recessive upwards, hence dominant when integrated down the imaginary axis from generic data
    Y=sing0();rr=r
    for (r0,st) in reversed(path):
        Y=run(*Y,r0+I*arb(st),-I*arb(st),0)
        sc=1/max(abs(z).mid() for M in Y for z in M.entries()); Y=tuple(mid(sc*M) for M in Y)
    Rp=regpart(Y,rp);Rm=regpart(across(Y),rm)
    Um=mid(Rm*Rp.inv())
    q=w-a*m/Ap;p=w-a*m/Am;Kp=Ap*q;Km=Am*p
    fp=1/(Ap*(4*d*d+4*Kp*Kp)*q*q);fm=1/(Am*(4*d*d+4*Km*Km)*p*p);ifi=4*w**4
    pi=arb.pi();Xx=pi*Kp/d;Zz=pi*Km/d
    c02=(q/p)*(1-(-2*Xx).exp())/(1-(-2*Zz).exp())
    lam2=1/c02
    W=[arb(1)/4]*n2+[Q2]*n1
    # test of the exact relation V^dag V=c0^2 R^dag R
    def form(M,f):
        o=acb_mat(nc,nc)
        for i in range(nc):
            for k in range(nc):
                o[i,k]=sum((M[j,i].conjugate()*W[j]*M[j,k] for j in range(nc)),acb(0))*f
        return o
    VV=form(Rm,fm);RR=form(Rp,fp*c02);dev=max(abs(VV[i,k]-RR[i,k]) for i in range(nc) for k in range(nc))/max(abs(z) for z in VV.entries())
    return dict(d=d,a=a,w=w,Q2=Q2,p=p,q=q,fm=fm,fp=fp,ifi=ifi,Dm=Dm,Ji=Ji,Um=Um,lam2=lam2,W=W,L1=L1,L2=L2,n1=n1,n2=n2,X1=X1,X2=X2,m=m,Zz=Zz,Am=Am,dev=float(dev.mid()),nc=nc)
def basis(L,X,m,sp,c):
    c=arb(c);P,Qe=abs(m+sp),abs(m-sp)
    nrm=(arb(math.factorial(P+Qe+1))/(arb(2)**(P+Qe)*math.factorial(P)*math.factorial(Qe))).sqrt()
    pwr=lambda b,e:(b**(e//2) if e%2==0 else b.sqrt()*b**(e//2)) if e>0 else arb(1)
    y=[nrm*pwr(1-c,P)*pwr(1+c,Qe)]
    for i in range(len(L)-1):
        o=X[i,i+1].real; v=(c-X[i,i].real)*y[i]-(X[i,i-1].real*y[i-1] if i else 0); y.append(v/o)
    return y
def dens(R,M,c):
    """sum over incident channels of |A(theta)|^2/4+Q^2|K(theta)|^2 for horizon amplitudes M J^-1 (unit incident flux)"""
    n1,n2,nc=R['n1'],R['n2'],R['nc'];T=M*R['Ji'];t=arb(0)
    if c is None:
        for j in range(nc):t+=sum((abs(T[i,j])**2*R['W'][i] for i in range(nc)),arb(0))/R['W'][j]
        return t
    y1,y2=basis(R['L1'],R['X1'],R['m'],1,c),basis(R['L2'],R['X2'],R['m'],2,c)
    for j in range(nc):
        A=sum((T[i,j]*y2[i] for i in range(n2)),acb(0));K=sum((T[n2+i,j]*y1[i] for i in range(n1)),acb(0))
        t+=(abs(A)**2/4+R['Q2']*abs(K)**2)/R['W'][j]
    return t
def gam(R,c):
    w=R['w'];cs=[None] if c is None else [c,-c]
    GD=sum((dens(R,R['Dm'],x) for x in cs),arb(0))/len(cs)*R['fm']*R['ifi']*R['p']/w
    GU=sum((dens(R,R['Um'],x) for x in cs),arb(0))/len(cs)*R['fm']*R['ifi']*R['lam2']*R['q']/w
    return GD,GU
def law(al,m,s,c):
    al=arb(al);s=arb(s);x=s-m*al;P2=arb(0) if c is None else (3*arb(c)**2-1)/2
    if m==0: g=((4+x*x)+4*al**2+s*s)*(1-P2)
    elif abs(m)==1: g=(4+x*x)*(1+P2/2)+(3*al**2+s*s)*(1-P2/2)-3*m*al*x*P2
    elif abs(m)==2: g=s*s*(1+P2)
    else: g=arb(0)
    return arb(4)/9*s**3*x*(1+x*x)*g
def e1(d,al,m,s,hi=3):
    R=solve_all(d,al,m,s,hi);d_=R['d'];out=[]
    for c in (None,1,0):
        GD,GU=gam(R,c);L=law(al,m,s,c)
        out.append((GD/d_**8,GU/d_**8,L))
    return R,out
if __name__=="__main__":
    d,al,m,s=sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4];hi=int(sys.argv[5]) if len(sys.argv)>5 else 3
    R,o=e1(d,al,m,s,hi)
    print(f"d={d} al={al} m={m:+d} s={s} hi={hi} relation V'V=c0^2R'R dev={R['dev']:.1e}")
    for nme,(GD,GU,L) in zip(("avg","pole","eq"),o):
        if bool(L==0) or abs(float(L.mid()))<1e-300:print("  ",nme,"law 0:",GD.str(5,radius=False),GU.str(5,radius=False));continue
        print("  ",nme,"(GD/law-1)/d=",((GD/L-1)/R['d']).str(16,radius=False)," (GU/law-1)/d=",((GU/L-1)/R['d']).str(16,radius=False),flush=True)
