# certified ground state on the axis (sector A: m=2, helicity -2): qhat=Q0+6c, ghat=phi0(1)^2/(2c), lower bound of Q1. python-flint 256 bits.
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import flint, sys, numpy as np
from flint import arb, ctx
import os;ctx.prec=int(os.environ["BITS"])
def q(n,d=1): return arb(n)/d
def lo(x): return x.lower()
def hi(x): return x.upper()
def mats(N):
    l=[arb(k) for k in range(2,N+4)];af=[arb(0)]+[((k*k-4)**2/(4*k*k-1)).sqrt()/k for k in l[1:]];bd=[4/(k*(k+1)) for k in l]
    return l,af,bd
def build(N):
    l,af,bd=mats(N) # rows 0..N+1 (two spill rows), columns j<N
    X={};X2={}
    for i in range(N+2):
        X[i,i]=bd[i]
        if i: X[i,i-1]=X[i-1,i]=af[i]
    for i in range(N+2):
        for j in range(max(0,i-2),i+1):
            s=arb(0)
            for k in range(max(0,j-1),min(N+4,j+2)):
                if abs(k-i)<=1:
                    def x(a,b): return bd[a] if a==b else (af[max(a,b)] if abs(a-b)==1 else arb(0))
                    s+=x(i,k)*x(k,j) if max(i,k,j)<len(bd) else 0
            X2[i,j]=X2[j,i]=s
    return l,X,X2
def entry(l,X,X2,c,i,j):
    e=(l[i]*(l[i]+1)+c*c-4*c) if i==j else arb(0)
    return e-4*c*X.get((i,j),arb(0))-c*c*X2.get((i,j),arb(0))
def cell(ca,cb,N,pre):
    l,X,X2=pre;cm=((ca+cb)/2).mid();D=hi(max(hi(cm-ca),hi(cb-cm)));c=cm
    M=np.zeros((N,N))
    for i in range(N):
        for j in range(max(0,i-2),min(N,i+3)): M[i,j]=float(entry(l,X,X2,c,i,j).mid())
    w,v=np.linalg.eigh(M);v0=v[:,0]*np.sign(v[0,0]);V=[arb(float(t)) for t in v0];nr=sum((t*t for t in V),arb(0)).sqrt();V=[t/nr for t in V]
    get=lambda T,i,j:T.get((i,j),arb(0))
    # H(c)=Q(c)+6c ; H'(c)=2c(1-x^2)+2-4x ; H''=2(1-x^2)
    A=[sum((entry(l,X,X2,c,i,j)*V[j] for j in range(max(0,i-2),min(N,i+3))),arb(0))+(6*c*V[i] if i<N else 0) for i in range(N+2)]
    x2=[sum((get(X2,i,j)*V[j] for j in range(max(0,i-2),min(N,i+3))),arb(0)) for i in range(N+2)]
    x1=[sum((get(X,i,j)*V[j] for j in range(max(0,i-1),min(N,i+2))),arb(0)) for i in range(N+2)]
    vv=V+[arb(0)]*2
    B=[2*c*(vv[i]-x2[i])+2*vv[i]-4*x1[i] for i in range(N+2)]; C=[vv[i]-x2[i] for i in range(N+2)]
    dot=lambda a,b:sum((s*t for s,t in zip(a,b)),arb(0));nm=lambda a:dot(a,a).sqrt()
    r0=dot(vv,A);b=dot(vv,B);cc=dot(vv,C);dl=arb(0,D)
    rho=r0+b*dl+cc*dl*dl                                   # Rayleigh quotient of H on the cell (c enters as cm+dl)
    res=hi(nm([A[i]-r0*vv[i] for i in range(N+2)])+D*nm([B[i]-b*vv[i] for i in range(N+2)])+D*D*nm([C[i]-cc*vv[i] for i in range(N+2)]))
    # lower bound of Q1+6c: inertia of the block at the centre with the coupling charged to the last two diagonals
    k1=hi(4*cb+cb*cb);z=arb(float((w[1]+6*float(c.mid()))*0.985-0.2-float(D)*(2*float(cb)+6)*0));tail=l[N]*(l[N]+1)+c*c-4*c-(4*cb+cb*cb)-k1+6*c
    if not tail>z: raise SystemExit('tail')
    d=[];L={}
    for i in range(N):
        for j in range(max(0,i-2),i+1):
            s=entry(l,X,X2,c,i,j)+((6*c-z-(k1 if i>=N-2 else 0)) if i==j else 0)
            for k in range(max(0,i-2),j):
                if (j,k) in L: s-=L[i,k]*L[j,k]*d[k]
            if i==j: d.append(s)
            else: L[i,j]=s/d[j]
    neg=sum(1 for t in d if t<0);pos=sum(1 for t in d if t>0)
    if neg!=1 or neg+pos!=N: raise SystemExit('inertia %d %d'%(neg,pos))
    q1=lo(z-D*(2*cb+6)-2*D*D)                              # ||H'||<=2c+6 on the cell
    G=lo(q1-rho);assert G>0 and hi(res/G)<q(1,2)
    sth=hi(res/G);qlo=lo(rho-res*res/G);qhi=hi(rho)
    # pole value: |f(1)|^2 <= (1/2)(1/L'+.4732/L'^2) ||(Q+L)f||^2 , L=L'+8c-3.75, L'=2c+2 ; f=component of v orthogonal to phi0
    Lp=2*ca+2;Lb=2*cb+2+8*cb-q(15,4)
    nq=hi(res+(abs(rho-6*arb(((ca+cb)/2).mid(),D)+Lb))*sth);e=hi(((1/Lp+q(4732,10000)/(Lp*Lp))/2).sqrt()*nq)
    v1=sum((V[i]*((2*l[i]+1)/2).sqrt() for i in range(N)),arb(0))
    ph=lo(v1-e);assert ph>0   # v=cos phi+ sin phi_perp, phi(1)>=v(1)-|sin phi_perp(1)| since cos<=1
    return qlo,qhi,lo(ph*ph/(2*cb)),lo(q1-qhi)/(2*cb),e/v1
if __name__=='__main__':
    part,np_=int(sys.argv[1]),int(sys.argv[2]);import math
    A0,A1=(float(sys.argv[3]),float(sys.argv[4])) if len(sys.argv)>4 else (.2,12.);NB=int(sys.argv[5]) if len(sys.argv)>5 else 46
    n0=int(math.log(A1/A0)/(.0075 if NB==46 else .006))+1;ed=[arb(int(round(A0*math.exp(math.log(A1/A0)*i/n0)*10**6)))/10**6 for i in range(n0+1)]
    pre=build(NB)
    for i in range(part*n0//np_,(part+1)*n0//np_):
        a=cell(ed[i],ed[i+1],NB,pre);print('%.6f %.6f %.8f %.8f %.8f %.5f %.2e'%(float(ed[i].mid()),float(ed[i+1].mid()),float(a[0])-1e-8,float(a[1])+1e-8,float(a[2])-1e-8,float(a[3])-1e-5,float(hi(a[4])) if hasattr(a[4],'upper') else a[4]),flush=True)
