# Piece A test. General (l,m), s=-2, alpha=2a^2/((1+d)d): two-sided eigenvalue and |S(x)|^2 enclosures with the pole-safe lemma, plus the lemma itself. python-flint 256 bits.
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import sys, numpy as np, time
from flint import arb, ctx
import os;ctx.prec=int(os.environ["BITS"])
q=lambda n,d=1:arb(n)/d
lo=lambda x:x.lower()
hi=lambda x:x.upper()
def setup(m,N):
    l0=max(2,abs(m));L=[arb(l0+k) for k in range(N+3)]
    b=[2*q(m)/(l*(l+1)) for l in L];a=[arb(0)]+[((l*l-m*m)*(l*l-4)/(4*l*l-1)).sqrt()/l for l in L[1:]]
    return l0,L,a,b
def ops(m,N,c):
    l0,L,a,b=setup(m,N);n=N+2;g=lambda i,j:(b[i] if i==j else a[max(i,j)] if abs(i-j)==1 else arb(0))
    Q={}
    for i in range(n):
        for j in range(max(0,i-2),min(n,i+3)):
            x2=sum((g(i,k)*g(k,j) for k in range(max(0,min(i,j)-1),min(N+3,max(i,j)+2)) if abs(k-i)<=1 and abs(k-j)<=1),arb(0))
            Q[i,j]=(L[i]*(L[i]+1)+c*c-2*c*m if i==j else arb(0))-4*c*g(i,j)-c*c*x2
    return l0,L,a,b,Q
def inertia(Q,L,m,c,N,z,shift):
    k1=hi(4*c+c*c) if shift else arb(0)
    if shift: assert L[N]*(L[N]+1)+c*c-2*c*m-2*k1>z
    d=[];T={}
    for i in range(N):
        for j in range(max(0,i-2),i+1):
            s=Q[i,j]-((z+(k1 if i>=N-2 else 0)) if i==j else 0)
            for k in range(max(0,i-2),j): s-=T[i,k]*T[j,k]*d[k]
            if i==j: d.append(s)
            else: T[i,j]=s/d[j]
    n=sum(1 for t in d if t<0);assert n+sum(1 for t in d if t>0)==N
    return n
def basis(m,l0,a,b,N,x):
    # normalised harmonics by (x-b)S_l=a_{l+1}S_{l+1}+a_l S_{l-1}; first one C(1+x)^{|m+2|/2}(1-x)^{|m-2|/2}
    p,r=abs(m+2),abs(m-2);C=arb(1)
    # int (1+x)^p(1-x)^r = 2^{p+r+1} p! r!/(p+r+1)!
    I=arb(2)**(p+r+1)*arb(p).fac()*arb(r).fac()/arb(p+r+1).fac() if hasattr(arb,'fac') else arb(2)**(p+r+1)*arb(p+1).gamma()*arb(r+1).gamma()/arb(p+r+2).gamma()
    f=((1+x)**p*(1-x)**r/I).sqrt() if p+r else (1/I).sqrt()
    S=[f];S.append((x-b[0])*S[0]/a[1])
    for k in range(1,N-1): S.append(((x-b[k])*S[k]-a[k]*S[k-1])/a[k+1])
    return S
def run(m,c,N,J,xs):
    l0,L,a,b,Q=ops(m,N,c);M=np.zeros((N,N))
    for (i,j),v in Q.items():
        if i<N and j<N: M[i,j]=float(v.mid())
    w,v=np.linalg.eigh(M);low=[];up=[]
    for j in range(J+1):
        g=min(w[j+1]-w[j],w[j]-w[j-1] if j else 9e9)*.02
        assert inertia(Q,L,m,c,N,arb(w[j]-g),True)==j and inertia(Q,L,m,c,N,arb(w[j]+g),False)==j+1;low.append(arb(w[j]-g));up.append(arb(w[j]+g))
    BS=[basis(m,l0,a,b,N,x) for x in xs];rows=[]
    for j in range(J):
        V=[arb(float(t)) for t in v[:,j]]
        # two steps of inverse iteration would sharpen this; double-precision vectors are enough here
        nr=sum((t*t for t in V),arb(0)).sqrt();V=[t/nr for t in V]
        A=[sum((Q[i,k]*V[k] for k in range(max(0,i-2),min(N,i+3))),arb(0)) for i in range(N+2)]
        rho=sum((A[i]*V[i] for i in range(N)),arb(0));res=hi(sum(((A[i]-(rho*V[i] if i<N else 0))**2 for i in range(N+2)),arb(0)).sqrt())
        G=low[j+1]-rho
        if j and rho-up[j-1]<G: G=rho-up[j-1]
        G=lo(G);assert G>0;sth=hi(res/G);lam=(lo(rho-res*res/G),hi(rho+res*res/G))
        Lp=arb(2*float(c)+4+abs(w[j]));Lb=Lp+8*c-q(15,4);e=hi(((1/Lp+q(4732,10000)/(Lp*Lp))/2).sqrt()*(res+abs(rho+Lb)*sth));dens=[]
        for S in BS:
            f=abs(sum((V[i]*S[i] for i in range(N)),arb(0)));l=lo(f)-e;dens.append((lo(l*l) if l>0 else arb(0),hi(((f+e)/(1-sth*sth).sqrt())**2)))
        rows.append((w[j],lam,dens,e))
    return rows
if __name__=='__main__':
    al=[(0,1),(1,100),(4,100),(8,100),(4,35)];k=int(sys.argv[1]);an,ad=al[k];alpha=q(an,ad);d=2/(2+alpha);a=(1-d*d).sqrt() if an else arb(0)
    xs=[q(0),q(1,4),q(1,2),q(3,4),q(95,100),q(999,1000),q(1)];worstl=0;worstd=0;n=0;t=time.time();ex=0;pol=[]
    for om in (1,5,20,40):
        c=a*om
        for m in range(-4,9):
            for j,(w,lam,dens,e) in enumerate(run(m,c,44,6,xs)):
                n+=1;worstl=max(worstl,float(lam[1]-lam[0]));worstd=max([worstd]+[float(u-l) for l,u in dens])
                if an==0: ex=max(ex,float(abs((lam[0]+lam[1])/2-q((max(2,abs(m))+j)*(max(2,abs(m))+j+1)))))
                if m==2 and j==0: pol.append('om=%d c=%.3f lam=%.6f S^2(x=0,.5,1)=%.6f,%.6f,%.6f'%(om,float(c),float(lam[0]),float(dens[0][0]),float(dens[2][0]),float(dens[-1][0])))
                assert m==2 or dens[-1][0]<arb('1e-9')
    print('alpha=%d/%d a=%.6f modes %d eigenvalue width<=%.1e density width<=%.1e'%(an,ad,float(a),n,worstl,worstd),('| exact l(l+1) at alpha=0 within %.1e'%ex) if an==0 else '','| %.1fs'%(time.time()-t));print('   '+'\n   '.join(pol))
