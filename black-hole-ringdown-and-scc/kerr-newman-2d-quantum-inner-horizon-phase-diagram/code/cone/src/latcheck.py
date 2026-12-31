# Independent python-flint implementation (640 bits; balls recentred after every Taylor step, so this is a high-precision check, not an enclosure) of the exact coupled exterior problem at finite a.
# Outputs tr Gamma over near channels l=1,2 and compares with the corner law. Taylor/asymptotic tails are cut at a tested order, not bounded.
import sys
from flint import acb, arb, acb_mat, ctx
ctx.prec=640
I=acb(0,1)
def mid(M):
    return acb_mat(M.nrows(),M.ncols(),[acb(z.real.mid(),z.imag.mid()) for z in M.entries()])
def gamma_trace(d,al,m,s,hi=3,NT=120):
    d=arb(d);a=arb(al)*d;Q2=1-d*d-a*a;w=arb(s)*d+0
    L1=[l for l in range(max(1,abs(m)),hi+1)];L2=[l for l in range(max(2,abs(m)),hi+1)];n1,n2=len(L1),len(L2);nc=n1+n2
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
    E1=acb_mat(n1,n1);E2=acb_mat(n2,n2)
    for i in range(n1):E1[i,i]=1
    for i in range(n2):E2[i,i]=1
    rp=1+d;rm=1-d;c=a*a+Q2;Ap=rp*rp+a*a
    aw=acb(a*w);c3=3*I*a
    def run(A,K,B,Z,r0,h,hor):
        D0=acb(0) if hor else (r0-rp)*(r0-rm);D1=2*r0-2
        g0=2*I*(w*(r0*r0+a*a)-a*m)+D1;g1=4*I*w*r0+2;g2=2*I*w
        P1=(r0*E1-I*a*X1).inv();P2=(r0*E2-I*a*X2).inv();Rone=(r0*E1+I*a*X1).inv();R2=(r0*E2+I*a*X2).inv()
        z1=acb_mat(n1,nc);z2=acb_mat(n2,nc)
        PA=PPA=PS=RS=RRS=z2;PK=PB=PPB=RK=RRK=z1;Bm=Bmm=PBm=PBmm=z1;Zm=Zmm=PZm=PZmm=z2
        sA,sK,sB,sZ=z2,z1,z1,z2;hp=acb(1)
        for n in range(NT):
            PPAm,RRKm=PPA,RRK
            PA=P2*(A-PA);PPA=P2*(PA-PPA);PK=P1*(K-PK);RK=Rone*(K-RK);RRK=Rone*(RK-RRK)
            rb=La*A-S*(aw*A+c3*PA)+6*K-8*Q2*RK+4*Q2*(r0*RRK+RRKm)
            rz=St*(aw*K+c3*PK)-Lt*K+2*(r0*PPA+PPAm)-PA
            if hor:
                q=1/(D1*n-g0)
                B=q*(rb+g1*Bm+g2*Bmm-3*(D1*PBm+PBmm)-(n-1)*Bm);Z=q*(rz+g1*Zm+g2*Zmm-3*(D1*PZm+PZmm)-(n-1)*Zm)
            PPBm,RRSm=PPB,RRS
            PB=P1*(B-PB);PPB=P1*(PB-PPB);PS=P2*(Z-PS);RS=R2*(Z-RS);RRS=R2*(RS-RRS)
            sA=sA+hp*A;sK=sK+hp*K;sB=sB+hp*B;sZ=sZ+hp*Z
            An=(1/acb(n+1))*(Lt*B-St*(aw*B+c3*PB)+3*PA+6*Z-4*Q2*RS-4*Q2*(r0*RRS+RRSm))
            Kn=(1/acb(n+1))*(S*(aw*Z+c3*PS)-La*Z+3*PK+4*(r0*PPB+PPBm)-2*PB)
            if not hor:
                q=1/(D0*(n+1))
                Bn=q*(rb+g0*B+g1*Bm+g2*Bmm-3*(D0*PB+D1*PBm+PBmm)-D1*n*B-(n-1)*Bm)
                Zn=q*(rz+g0*Z+g1*Zm+g2*Zmm-3*(D0*PS+D1*PZm+PZmm)-D1*n*Z-(n-1)*Zm)
            Bmm,Bm,Zmm,Zm,PBmm,PBm,PZmm,PZm=Bm,B,Zm,Z,PBm,PB,PZm,PS
            A,K=An,Kn
            if not hor:B,Z=Bn,Zn
            hp=hp*h
        return mid(sA),mid(sK),mid(sB),mid(sZ)
    def to_inner(A0,K0):
        # regular-at-r+ solution continued through the interior to r_- (regular part = value, other branch vanishes like (r-r_-)^2)
        A,K,B,Z=run(A0,K0,acb_mat(n1,nc),acb_mat(n2,nc),acb(rp),acb(-arb(0.7)*d),True)
        dl=arb(1.3)*d;r=acb(rp-arb(0.7)*d)
        for _ in range(48):
            up=2*d-dl; st=arb(0.5)*(dl if bool(dl<up) else up)
            A,K,B,Z=run(A,K,B,Z,r,acb(-st),False);r=r-st;dl=dl-st
        return A,K
    A=acb_mat(n2,nc);K=acb_mat(n1,nc)
    for i in range(n2):A[i,i]=1
    for i in range(n1):K[i,n2+i]=1
    Am,Km=to_inner(A,K)
    y=arb(0.7*float(d));A,K,B,Z=run(A,K,acb_mat(n1,nc),acb_mat(n2,nc),acb(rp),I*y,True)
    fw,fd=float(w),float(d);Y=70/fw;yy=float(y);r=acb(rp)+I*y
    while yy<Y:
        st=min(0.38*yy,9/(2*fw*(1+ (1+yy*0)/max(yy,1e-30)*0)+2*fw*1/(yy*yy+fd*fd)+hi/(yy) if yy<1 else 2*fw*(1+2/yy)+hi/yy))
        if yy+st>Y: st=Y-yy
        h=I*arb(st);A,K,B,Z=run(A,K,B,Z,r,h,False);r=r+h;yy+=st
    # slow series at infinity: A,K ~ r^3 sum, recursion with finite matrices (powers of iaX)
    N=70;ia=I*a;iw=1/(2*I*w);k0=w*a*a-a*m
    As,Ks,Bs,Zs=[],[],[],[]
    A0=acb_mat(n2,nc);K0=acb_mat(n1,nc)
    for i in range(n2):A0[i,i]=1
    for i in range(n1):K0[i,n2+i]=1
    pows=lambda X_,n_:[X_**0]*1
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
    J=F.solve(G);Ji=J.inv()
    q=w-a*m/Ap;Kp=Ap*q;wt=[arb(1)/4]*n2+[Q2]*n1;fp=1/(Ap*(4*d*d+4*Kp*Kp)*q*q);ifi=4*w**4
    tr=arb(0);lab=L2+L1
    for i in range(nc):
        if lab[i]<=2:tr+=sum((abs(Ji[i,j])**2/wt[j] for j in range(nc)),arb(0))*wt[i]
    p=w-a*m/(rm*rm+a*a)
    return dict(tr=tr*fp*ifi*q/w,AJ=Am*Ji,KJ=Km*Ji,wt=wt,lab=lab,n2=n2,n1=n1,L1=L1,L2=L2,X1=X1,X2=X2,norm=ifi*q/w/((rm*rm+a*a)*(4*d*d+4*(p*(rm*rm+a*a))**2))*1/(q*q)*1,Q2=Q2,p=p,q=q,fp=fp)

import math
def basis(L,X,m,sp,c):
    s_=math.sqrt(1-c*c); l0=L[0]
    if sp==1:
        y0={(1,1):math.sqrt(3)/2*(1-c),(1,0):math.sqrt(1.5)*s_,(1,-1):math.sqrt(3)/2*(1+c),(2,2):math.sqrt(5)/2*(1-c)*s_,(2,-2):math.sqrt(5)/2*(1+c)*s_}[(l0,m)]
    else:
        y0={2:math.sqrt(5)/4*(1-c)**2,1:math.sqrt(5)/2*(1-c)*s_,0:math.sqrt(15/8)*s_**2,-1:math.sqrt(5)/2*(1+c)*s_,-2:math.sqrt(5)/4*(1+c)**2}[m]
    y=[y0]
    for i in range(len(L)-1):
        o=float(X[i,i+1].real.mid()); v=(c-float(X[i,i].real.mid()))*y[i]-(float(X[i,i-1].real.mid())*y[i-1] if i else 0); y.append(v/o)
    return y
def dens(R,m,c):
    y1,y2=basis(R['L1'],R['X1'],m,1,c),basis(R['L2'],R['X2'],m,2,c); t=0.
    for i,l in enumerate(R['lab']):
        if l>2: continue
        a=sum(complex(R['AJ'][k,i])*y2[k] for k in range(R['n2'])); b=sum(complex(R['KJ'][k,i])*y1[k] for k in range(R['n1']))
        t+=(abs(a)**2/4+float(R['Q2'].mid())*abs(b)**2)/float(R['wt'][i].mid())
    return t*float(R['norm'].mid())
def law(d,al,m,s,c):
    x=s-m*al;P2=(3*c*c-1)/2
    if m==0: g=((4+x*x)+4*al**2+s*s)*(1-P2)
    elif abs(m)==1: g=(4+x*x)*(1+P2/2)+(3*al**2+s*s)*(1-P2/2)-3*m*al*x*P2
    else: g=s*s*(1+P2)
    return 4/9*s**3*x*(1+x*x)*g*d**8
if __name__=="__main__":
    al=sys.argv[1];d=sys.argv[2]
    for m,s in [(int(sys.argv[3]),sys.argv[4])]:
        HI=int(sys.argv[5]) if len(sys.argv)>5 else 2; R=gamma_trace(d,al,m,s,hi=max(HI,2)); out=[]
        for c in (1.0-1e-13,0.6,0.0):
            v=(dens(R,m,c)+dens(R,m,-c))/2; L=law(float(d),float(al),m,float(s),c)
            out.append(f"{v/L:.6f}" if abs(L)>1e-60 else f"abs {v/float(d)**8:.1e}")
        x=float(s)-m*float(al)
        print(f"d={d} al={al} m={m:+d} s={s} ratio num/law pole={out[0]} c=0.6:{out[1]} equator={out[2]}",flush=True)
