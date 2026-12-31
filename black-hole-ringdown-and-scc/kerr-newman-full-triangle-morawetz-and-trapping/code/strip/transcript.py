if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

# Arb certificate (python-flint), Taylor models of order 1 in (s,t), x0=xc+hx s, K=kc+hk t, |s|,|t|<=1 ; Bernstein basis in u=X/(1+X), x=x0 X.
import pickle, sys, time
from flint import arb, arb_mat, ctx, fmpq
from math import comb
from multiprocessing import Pool
ctx.prec=96
Q2MAX=fmpq(int(sys.argv[1]),1000); UN=arb(0,1)
def ab(z): return z.abs_upper()
class TM:
    __slots__=("c","g","h","r")
    def __init__(s,c,g=None,h=None,r=None): s.c=arb(c); s.g=arb(0) if g is None else g; s.h=arb(0) if h is None else h; s.r=arb(0) if r is None else r
    def __add__(a,b):
        if not isinstance(b,TM): return TM(a.c+b,a.g,a.h,a.r)
        return TM(a.c+b.c,a.g+b.g,a.h+b.h,a.r+b.r)
    __radd__=__add__
    def __neg__(a): return TM(-a.c,-a.g,-a.h,-a.r)
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return (-a)+b
    def lin(a): return UN*(ab(a.g)+ab(a.h))
    def dev(a): return a.lin()+a.r
    def rng(a): return a.c+a.dev()
    def __mul__(a,b):
        if not isinstance(b,TM): return TM(a.c*b,a.g*b,a.h*b,a.r*b)
        return TM(a.c*b.c,a.c*b.g+a.g*b.c,a.c*b.h+a.h*b.c,a.c*b.r+a.r*b.c+a.dev()*b.dev())
    __rmul__=__mul__
    def inv(a):
        i=1/a.c; d=a.dev(); return TM(i,-a.g*i*i,-a.h*i*i,-a.r*i*i+d*d*i*i/a.rng())
    def sqrt(a):
        q=a.c.sqrt(); d=a.dev(); w=q+a.rng().sqrt(); return TM(q,a.g/(2*q),a.h/(2*q),a.r/(2*q)-d*d/(2*q*w*w))
NM=("vm","vp","w2p","w2m"); DAT={}
def prep(nm):
    T=pickle.load(open(nm+".mon","rb")); lcm=max(q for _,_,q in T); dg=max(m[0] for m,_,_ in T); lo=min(m[0] for m,_,_ in T)
    n=dg-lo; ek=[min([m[3] for m,_,_ in T if m[0]==j],default=0) for j in range(lo,dg+1)]
    r=0
    while r<=n and ek[n-r]>=1: r+=1           # top group rows divisible by K
    # factor K^{ek_j} out of the top-group rows
    keys={}; ent=[]
    for m,p,q in T:
        j=m[0]-lo; kk=m[3]-(ek[j] if j>n-r else 0); mon=(m[1]+m[0],m[2],kk,m[4],m[5],m[6])     # x^j -> x0^j X^j
        i=keys.setdefault(mon,len(keys)); ent.append((j,i,fmpq(p,q)/comb(n,j)))
    ent2=[(j,i,v) for j,i,v in ent]
    M=arb_mat(n+1,len(keys))
    for j,i,v in ent2: M[j,i]=M[j,i]+arb(v)
    ks=[None]*len(keys)
    for mon,i in keys.items(): ks[i]=mon
    return dict(n=n,r=r,ek=[ek[j] if j>n-r else 0 for j in range(n+1)],M=M,ks=ks)
for nm in NM: DAT[nm]=prep(nm)
def splitmats(n):
    L=arb_mat(n+1,n+1);R=arb_mat(n+1,n+1)
    for i in range(n+1):
        for j in range(i+1): L[i,j]=arb(fmpq(comb(i,j),2**i)); R[n-i,n-j]=arb(fmpq(comb(i,j),2**i))
    return L,R
SP={n:splitmats(n) for n in {DAT[k]["n"] for k in NM}}
def low(A,i): return A[i,0]-ab(A[i,1])-ab(A[i,2])-ab(A[i,3])
def ptab(z,n):
    t=[TM(1)]
    for _ in range(n): t.append(t[-1]*z)
    return t
def evalp(nm,vs,tabs):
    d=DAT[nm]; ks=d["ks"]; V=arb_mat(len(ks),4); c2={}
    for i,m in enumerate(ks):
        k1=m[:3]; k2=m[3:]
        if k1 not in c2: c2[k1]=tabs[0][k1[0]]*tabs[1][k1[1]]*tabs[2][k1[2]]
        if k2 not in c2: c2[k2]=tabs[3][k2[0]]*tabs[4][k2[1]]*tabs[5][k2[2]] if 1 else None
        z=c2[k1]*c2[k2]; V[i,0]=z.c;V[i,1]=z.g;V[i,2]=z.h;V[i,3]=z.r
    return d["M"]*V
def test(box):
    xa,xb,ka,kb=box
    X0=TM(arb((xa+xb)/2),arb((xb-xa)/2)); K=TM(arb((ka+kb)/2),None,arb((kb-ka)/2))
    ix=X0.inv(); ix2=ix*ix; Q2=2+K*(X0+1)-4*ix2; rq=Q2.rng(); amax=(2-X0)*ix2-K
    if bool(rq<0) or bool(rq>arb(Q2MAX)) or bool(amax.rng()<0): return "out",0
    D=1-Q2
    if not bool(D.rng()>0.05): return "split",0
    iD=D.inv(); A2=D-K; C1=8*ix2-2*K*X0; C0=12-4*Q2+4*Q2*A2*iD*iD; U=arb(9)/4+4*Q2
    if not bool(U.rng()>1): return "split",0
    U0=U.sqrt(); vs=(X0,Q2,K,C0,C1,U0)
    mx=[max(m[i] for nm in NM for m in DAT[nm]["ks"]) for i in range(6)]; tabs=[ptab(v,e) for v,e in zip(vs,mx)]
    B=[]; top=[]; S=[]; klo=arb(ka)
    kp=ptab(K,max(max(DAT[nm]["ek"]) for nm in NM))
    for nm in NM:
        d=DAT[nm]; A=evalp(nm,vs,tabs); n=d["n"]; r=d["r"]
        tg=all(bool(low(A,j)>0) for j in range(n-r+1,n+1))      # then those rows are >=0 since K>=0
        sc=arb_mat(n+1,1)
        for j in range(n+1):
            v=low(A,j); v=v.lower(); sc[j,0]=v*klo**d["ek"][j] if (j>n-r and bool(v>0)) else (v*arb(kb)**d["ek"][j] if j>n-r else v)
        S.append(sc)
        for j in range(n-r+1,n+1):
            z=TM(A[j,0],A[j,1],A[j,2],A[j,3])*kp[d["ek"][j]]; A[j,0]=z.c;A[j,1]=z.g;A[j,2]=z.h;A[j,3]=z.r
        B.append(A); top.append(r if tg else 0)
    def pos(A,skip): return all(bool(low(A,i)>0) for i in range(A.nrows()-skip))
    def posS(A,skip): return all(bool(A[i,0]>0) for i in range(A.nrows()-skip))   # skipped rows are >=0 by the top-group test
    X0r,Kr,C1r,C0r,Dr,Q2r=X0.rng(),K.rng(),C1.rng(),C0.rng(),D.rng(),rq
    st=[(B,S,fmpq(0),fmpq(1),0)]; cnt=0
    while st:
        P,Sg,ua,ub,dep=st.pop(); cnt+=1; last=(ub==1); sk=[t if last else 0 for t in top]
        ok=lambda i: pos(P[i],sk[i]) or posS(Sg[i],sk[i])
        if ok(0) and ok(1):
            if ok(2) and ok(3): continue
            u=arb((ua+ub)/2)+UN*arb((ub-ua)/2); w=1-u; X=u*X0r; T=Dr*X+2*w
            Fp=2*Kr*X**3+C1r*X**2*w-8*w**3; TF=Dr*(Kr*X**3+C1r*X**2*w+C0r*X*w**2+8*w**3)*X
            t1=arb(3)/2*T*T*Fp; rr=Q2r*(TF+T*Fp)*w
            # (ii) factored form of t1-rr: K X^3 [3T^2-Q2 w(D X+2T)] + w [1.5 T^2 a1 - Q2 w (D X a2 + T a1)]
            a1=C1r*X**2-8*w**2; a2=C1r*X**2+C0r*X*w+8*w**2
            if bool(a1>0) and bool(3*T*T-Q2r*w*(Dr*X+2*T)>0) and bool(arb(3)/2*T*T*a1-Q2r*w*(Dr*X*a2+T*a1)>0): continue
            if (bool(t1-rr>0) and bool(t1+rr>0)) or (bool(t1-rr<0) and bool(t1+rr<0)): continue
        if dep>=11: return "split",cnt
        um=(ua+ub)/2; Ls=[SP[A.nrows()-1][0]*A for A in P]; Rs=[SP[A.nrows()-1][1]*A for A in P]
        sL=[SP[A.nrows()-1][0]*A for A in Sg]; sR=[SP[A.nrows()-1][1]*A for A in Sg]
        st.append((Ls,sL,ua,um,dep+1)); st.append((Rs,sR,um,ub,dep+1))
    return "ok",cnt
def work(b0):
    st=[(b0,0)]; n=o=k=0; F=[]; md=0; t0=time.time()
    while st:
        b,dep=st.pop(); r,c=test(b); n+=1; md=max(md,dep)
        if r=="ok": k+=1; continue
        if r=="out": o+=1; continue
        if dep>=16: F.append(tuple(map(str,b))); break
        xa,xb,ka,kb=b
        if (xb-xa)>=(kb-ka): m=(xa+xb)/2; st+=[((xa,m,ka,kb),dep+1),((m,xb,ka,kb),dep+1)]
        else: m=(ka+kb)/2; st+=[((xa,xb,ka,m),dep+1),((xa,xb,m,kb),dep+1)]
    return n,o,k,md,F
if __name__=="__main__":
    print({nm:(DAT[nm]["n"],DAT[nm]["r"],DAT[nm]["ek"][-4:],len(DAT[nm]["ks"])) for nm in NM},flush=True)
    if len(sys.argv)>3:
        for h in (16,64,256):
            for (x,k) in ((1.0,.95),(1.4,.0),(1.42,.02),(1.9,0.),(1.8,.05),(1.5,.2)):
                xa=fmpq(int(x*1000),1000); ka=fmpq(int(k*1000),1000); t=time.time(); print(h,x,k,test((xa,xa+fmpq(1,h),ka,ka+fmpq(1,h))),"%.3f"%(time.time()-t),flush=True)
        sys.exit()
    t0=time.time(); N=32; J=[(1+fmpq(i,N),1+fmpq(i+1,N),fmpq(j,N),fmpq(j+1,N)) for i in range(N) for j in range(N)]
    n=o=k=0; F=[]; md=0; done=0
    with Pool(int(sys.argv[2]) if len(sys.argv)>2 else 1) as p:
        for a,b,c,m,f in p.imap_unordered(work,J):
            n+=a;o+=b;k+=c;md=max(md,m);F+=f; done+=1
            if done%64==0: print(done,n,k,len(F),"%.0fs"%(time.time()-t0),flush=True)
    print("Q^2 <= %s: boxes %d, certified %d, outside %d, max depth %d, FAILED %d, %.1fs"%(Q2MAX,n,k,o,md,len(F),time.time()-t0)); print(F[:8])

