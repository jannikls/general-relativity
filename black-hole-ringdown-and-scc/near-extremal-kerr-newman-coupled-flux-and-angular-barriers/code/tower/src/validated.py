if not __debug__: raise SystemExit("Certificate checks require Python without -O or -OO")
from majorant import Tail
"""Finite Taylor/Frobenius test. Step recurrence and basis ordering follow the flux solver loc.py.
No interval radii dropped. Independent two-point solves and Laurent recursion."""
import sys, time
from flint import acb, arb, acb_mat, ctx, fmpq
ctx.threads=1
I=acb(0,1)

def compare(a,Q,m,w,hi,NT,Y,cap):
    Q2=Q**2
    d=(1-Q2-a*a).sqrt()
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
        ball=Tail(a,Q2,w,m,hi,NT,rp,rm,r0,h,hor,g0,g1,g2)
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
            ball.observe(A,K,B,Z)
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
        return ball.inflate(sA,sK,sB,sZ)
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
    # Formal incoming top block r^3 (A0+...), bottom r (B0+...).
    # Laurent division by 1 - i a X/r uses one history slot per inverse.
    def propagate(cols,r,h):
        # Compose local transition matrices, controlling interval wrapping.
        M=eye(2*nc).entries()
        def split(data,n):
            k=0
            for rows in (n2,n1,n1,n2):
                yield acb_mat(rows,n,data[k:k+n*rows])
                k+=n*rows
        T=stack(run(*split(M,2*nc),r,h,0))
        return tuple(split((T*stack(cols)).entries(),nc))

    def incident(r):
        XA,XK=I*a*X2,I*a*X1
        A,K,B,Z=reg0()
        pa=ppa=ps=rs=rrs=Z
        pk=rk=rrk=pb=ppb=B
        tailB,tailZ=B,Z
        sb=[(B,pb)]*3
        sz=[(Z,ps)]*3
        Aout,Kout=A,K
        fac=acb(1)
        def delta(hist):
            (f,u),(g,v),(h,t)=hist
            return -n*f+3*u + (2*(n-2)-2*I*(w*a*a-a*m))*g-6*v+c*((4-n)*h+3*t)
        for n in range(2*Y):
            if n:
                A=(-1/acb(n))*(3*XA*pa+Lt*B-aw*St*B+6*Z+tailB)
                K=(-1/acb(n))*(3*XK*pk-La*Z+aw*S*Z+tailZ)
                fac=fac/r
                Aout+=fac*A
                Kout+=fac*K
            B=(1/(2*I*w))*(aw*S*A-La*A-6*K+c3*S*pa+4*Q2*(2*rk-rrk)+delta(sb))
            Z=(1/(2*I*w))*(Lt*K-aw*St*K-c3*St*pk+pa-2*ppa+delta(sz))
            pa=A+XA*pa
            ppa=pa+XA*ppa
            pk=K+XK*pk
            rk=K-XK*rk
            rrk=rk-XK*rrk
            tailB=-c3*St*pb-4*Q2*(rs+rrs)
            tailZ=c3*S*ps+2*(2*ppb-pb)
            pb=B+XK*pb
            ppb=pb+XK*ppb
            ps=Z+XA*ps
            rs=Z-XA*rs
            rrs=rs-XA*rrs
            sb=[(B,pb)]+sb[:2]
            sz=[(Z,ps)]+sz[:2]
        return top((r**3*Aout,r**3*Kout))
    def top(cols):
        return acb_mat(nc,nc,cols[0].entries()+cols[1].entries())
    def regular(frame,state):
        C=frame.solve(stack(state))
        return acb_mat(nc,nc,C.entries()[:nc*nc])
    y=min(arb('0.55')*d,arb(cap)*rm)
    H=acb(rp)+I*y
    U=run(*reg0(),acb(rp),I*y,1)
    Fplus=stack(U,run(*sing0(),acb(rp),I*y,2))
    r=H
    route=[]
    target=Y/w
    while r.imag<target:
        h=min(arb('.145')*r.imag,arb('1.25')/w,target-r.imag)
        route.append((r,I*h))
        U=propagate(U,r,I*h)
        r+=I*h
    Jinv=top(U).solve(incident(r))
    V=sing0()
    for r,h in reversed(route):
        V=propagate(V,r+h,-h)
    # Match the outgoing columns once, then carry them across a displaced chord.
    C=regular(Fplus,V).solve(Jinv)
    r=H
    count=0
    while r.real>rm:
        step=min(arb('.145')*min(abs(r-rp),abs(r-rm),r.real),r.real-rm)
        V=propagate(V,r,acb(-step))
        count+=1
        r-=step
    Fminus=stack(*(run(*seed(),acb(rm),I*y,j) for j,seed in enumerate((reg0,sing0),1)))
    inner=regular(Fminus,V)*C
    W=[arb(1)/4]*n2+[Q2]*n1
    def trace(M):
        return sum(abs(M[i,j])**2*W[i]/W[j] for i in range(nc) for j in range(nc))
    hp=w*Ap-a*m
    hm=w*Am-a*m
    q=hp/Ap
    p=hm/Am
    k=-2*arb.pi()/d
    outer=trace(Jinv)*w**3/(hp*(d*d+hp*hp))
    inside=trace(inner)*w**3/(hm*(d*d+hm*hm))*(k*hm).expm1()/(k*hp).expm1()
    return outer,inside,outer/inside-1,len(route),count

if __name__=="__main__":
    bits,case,L,N,Y=map(int,sys.argv[1:6])
    cap=sys.argv[6]
    ctx.prec=bits
    t=time.monotonic()
    a,Q,m,w=[('0.6','.5',1,'.4'),('0.6','.05',2,'.5'),('.005',arb('.99995').sqrt(),1,'.01')][case]
    print('start',bits,case,a,Q,m,w,L,N,Y,cap,flush=True)
    b,c,x,up,across=compare(arb(a),arb(Q),m,arb(w),L,N,Y,cap)
    for kind,values in sorted(Tail.peak.items()):print("kind",kind,"ratio cF tail",*[v.str(8) for v in values])
    print("result",bits,case,L,N,Y,cap,up,across,*[v.str(24) for v in (b,c,x)],"acc",x.rel_accuracy_bits(),"seconds",round(time.monotonic()-t,2),flush=True)
