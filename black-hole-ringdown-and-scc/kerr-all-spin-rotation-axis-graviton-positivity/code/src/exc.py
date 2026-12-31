# certified excited levels on the axis, sector A: for c-cells, qhat_j >= (lower), ghat_j=phi_j(1)^2/(2c) <= (upper), j=0..J-1, and a lower bound of qhat_J
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import sys, math, numpy as np
from ang import *
def inertia(l,X,X2,c,N,z,shift):
    k1=hi(4*c+c*c) if shift else arb(0)          # coupling to the rest: |blocks| <= 4c|X|+c^2|X^2|, charged to the last two diagonals and to the tail
    if shift:
        tail=l[N]*(l[N]+1)+c*c-4*c-(4*c+c*c)-k1+6*c
        if not tail>z: raise SystemExit('tail')
    d=[];L={}
    for i in range(N):
        for j in range(max(0,i-2),i+1):
            s=entry(l,X,X2,c,i,j)+((6*c-z-(k1 if i>=N-2 else 0)) if i==j else 0)
            for k in range(max(0,i-2),j): s-=L[i,k]*L[j,k]*d[k]
            if i==j: d.append(s)
            else: L[i,j]=s/d[j]
    neg=sum(1 for t in d if t<0);assert neg+sum(1 for t in d if t>0)==N
    return neg
def cellx(ca,cb,N,pre,J):
    l,X,X2=pre;c=((ca+cb)/2).mid();D=hi(max(hi(c-ca),hi(cb-c)));get=lambda T,i,j:T.get((i,j),arb(0));cf=float(c)
    M=np.zeros((N,N))
    for i in range(N):
        for j in range(max(0,i-2),min(N,i+3)): M[i,j]=float(entry(l,X,X2,c,i,j).mid())
    w,v=np.linalg.eigh(M);w=w+6*cf;drift=hi(D*(2*cb+6)+2*D*D);low=[];upp=[]
    for j in range(J+1):
        g=min(w[j+1]-w[j],w[j]-w[j-1] if j else 9e9)*.04
        assert inertia(l,X,X2,c,N,arb(w[j]-g),True)==j;low.append(lo(arb(w[j]-g)-drift))      # qhat_j >= low[j] on the cell
        if j<J: assert inertia(l,X,X2,c,N,arb(w[j]+g),False)==j+1;upp.append(hi(arb(w[j]+g)+drift))
    out=[]
    for j in range(J):
        V=[arb(float(t)) for t in v[:,j]];nr=sum((t*t for t in V),arb(0)).sqrt();V=[t/nr for t in V]
        A=[sum((entry(l,X,X2,c,i,k)*V[k] for k in range(max(0,i-2),min(N,i+3))),arb(0))+(6*c*V[i] if i<N else 0) for i in range(N+2)]
        x2=[sum((get(X2,i,k)*V[k] for k in range(max(0,i-2),min(N,i+3))),arb(0)) for i in range(N+2)]
        x1=[sum((get(X,i,k)*V[k] for k in range(max(0,i-1),min(N,i+2))),arb(0)) for i in range(N+2)]
        vv=V+[arb(0)]*2;B=[2*c*(vv[i]-x2[i])+2*vv[i]-4*x1[i] for i in range(N+2)];C=[vv[i]-x2[i] for i in range(N+2)]
        dot=lambda a,b:sum((s*t for s,t in zip(a,b)),arb(0));nm=lambda a:dot(a,a).sqrt()
        r0=dot(vv,A);b=dot(vv,B);cc=dot(vv,C);dl=arb(0,D);rho=r0+b*dl+cc*dl*dl
        res=hi(nm([A[i]-r0*vv[i] for i in range(N+2)])+D*nm([B[i]-b*vv[i] for i in range(N+2)])+D*D*nm([C[i]-cc*vv[i] for i in range(N+2)]))
        G=lo(low[j+1]-rho)
        if j: g2=lo(rho-upp[j-1]);G=g2 if g2<G else G
        assert G>0 and res<G;sth=hi(res/G);cth=lo((1-sth*sth).sqrt());ql=lo(rho-res);ql=ql if ql>low[j] else low[j]
        Lp=arb(max(2*cf+2,.8*w[j]));Lb=Lp+8*arb(c,D)-q(15,4);nq=hi(res+abs(rho-6*arb(cf,D)+Lb)*sth);e=hi(((1/Lp+q(4732,10000)/(Lp*Lp))/2).sqrt()*nq)
        v1=abs(sum((V[i]*((2*l[i]+1)/2).sqrt() for i in range(N)),arb(0)));out+=[float(ql)-1e-6,float(hi(((v1+e)/cth)**2/(2*ca)))+1e-6]
    return out+[float(low[J])-1e-6]
if __name__=='__main__':
    P,PN,A0,A1,NB,J,st=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),float(sys.argv[7])
    n0=int(math.log(A1/A0)/st)+1;ed=[arb(int(round(A0*math.exp(math.log(A1/A0)*i/n0)*10**6)))/10**6 for i in range(n0+1)];pre=build(NB)
    for i in range(P,n0,PN): print(' '.join('%.15g'%x for x in [float(ed[i].mid()),float(ed[i+1].mid())]+cellx(ed[i],ed[i+1],NB,pre,J)),flush=True)
