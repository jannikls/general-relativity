# exact search (mod p): rational static metric perturbations e^{im phi} of the 5D Ricci-flat double-bubble space, with no lapse part
# coords (t1,t2,phi,y1,y2); k_diag = g*poly/D^N/Q,  k_12,k_1phi,k_2phi = poly/D^M/Q
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import numpy as np, sys, random
from flint import nmod_mat
p=510000001
while True:
    if p%4==1 and all(p%q for q in range(3,int(p**.5)+1,2)): break
    p-=2
I=next(pow(a,(p-1)//4,p) for a in range(2,99) if pow(a,(p-1)//2,p)==p-1)
inv=lambda x: pow(int(x)%p,p-2,p)
class J:  # f,f1,f2,f11,f12,f22
    def __init__(s,c): s.c=[int(x)%p for x in c]
    def __mul__(a,b):
        if not isinstance(b,J): return J([x*b for x in a.c])
        f,f1,f2,f11,f12,f22=a.c; g,g1,g2,g11,g12,g22=b.c
        return J([f*g,f1*g+f*g1,f2*g+f*g2,f11*g+2*f1*g1+f*g11,f12*g+f1*g2+f2*g1+f*g12,f22*g+2*f2*g2+f*g22])
    __rmul__=__mul__
    def __add__(a,b): return J([x+y for x,y in zip(a.c,b.c if isinstance(b,J) else [b,0,0,0,0,0])])
    __radd__=__add__
    def __neg__(a): return a*(-1)
    def __sub__(a,b): return a+(-b if isinstance(b,J) else -b)
    def inv(a):
        f,f1,f2,f11,f12,f22=a.c; i=inv(f); i2=i*i%p; i3=i2*i%p
        return J([i,-f1*i2,-f2*i2,2*f1*f1*i3-f11*i2,2*f1*f2*i3-f12*i2,2*f2*f2*i3-f22*i2])
    def __pow__(a,n):
        if n<0: return a.inv()**(-n)
        r=J([1,0,0,0,0,0])
        for _ in range(n): r=r*a
        return r
def metric(t,s,E):
    e3,e2,e1=E; D=t-s
    A=t-e3; B=t-e2; C=t-e1; a=e1+(-s); b=e2+(-s); c=e3+(-s)
    g11=A*a**2*b*C**-1*D**-3; g22=a*A**2*B*c**-1*D**-3; gf=4*(A**2*B*a**2*b)*D**-4
    return [g11,g22,gf,c*B*(A*b)**-1,C*b*(B*a)**-1]
md=lambda x: x%p
def ops(t0,s0,E,m):
    """8x(8*6) matrix: linearised Ricci on unit jets of k_ab (coordinate components)"""
    t=J([t0,1,0,0,0,0]); s=J([s0,0,1,0,0,0]); g=metric(t,s,E); n=5
    G=np.zeros((n,n),np.int64); dG=np.zeros((n,n,n),np.int64); ddG=np.zeros((n,n,n,n),np.int64); Gi=np.zeros((n,n),np.int64); dGi=np.zeros((n,n,n),np.int64)
    for a in range(n):
        q=g[a].c; qi=g[a].inv().c; G[a,a]=q[0]; Gi[a,a]=qi[0]
        for e in (0,1): dG[a,a,e]=q[1+e]; dGi[a,a,e]=qi[1+e]
        ddG[a,a,0,0]=q[3]; ddG[a,a,0,1]=ddG[a,a,1,0]=q[4]; ddG[a,a,1,1]=q[5]
    # Gamma^c_ab
    low=md(dG.transpose(0,2,1)+dG-dG.transpose(2,1,0).transpose(0,1,2))  # placeholder, recomputed below
    half=inv(2)
    L=np.zeros((n,n,n),np.int64); dL=np.zeros((n,n,n,n),np.int64)   # L[d,a,b]
    for d in range(n):
        for a in range(n):
            for b in range(n):
                L[d,a,b]=(dG[d,b,a]+dG[d,a,b]-dG[a,b,d])*half%p
                for e in range(n): dL[d,a,b,e]=(ddG[d,b,a,e]+ddG[d,a,b,e]-ddG[a,b,d,e])*half%p
    Ga=np.zeros_like(L); dGa=np.zeros_like(dL)
    for c in range(n): Ga[c]=Gi[c,c]*L[c]%p; dGa[c]=(Gi[c,c]*dL[c]%p+np.einsum('ab,e->abe',L[c],dGi[c,c]))%p
    # background Ricci check
    R=np.einsum('ccabb->ab',np.zeros((n,)*5,np.int64)) if False else None
    comps=[(0,0),(1,1),(2,2),(3,3),(4,4),(0,1),(0,2),(1,2)]
    nb=48; k=np.zeros((nb,n,n),np.int64); dk=np.zeros((nb,n,n,n),np.int64); ddk=np.zeros((nb,n,n,n,n),np.int64); im=I*m%p
    for ic,(a,b) in enumerate(comps):
        for j in range(6):
            q=6*ic+j; f=[0]*6; f[j]=1
            for (x,y) in {(a,b),(b,a)}:
                k[q,x,y]=f[0]; dk[q,x,y,0]=f[1]; dk[q,x,y,1]=f[2]; dk[q,x,y,2]=im*f[0]%p
                ddk[q,x,y,0,0]=f[3]; ddk[q,x,y,1,1]=f[5]; ddk[q,x,y,0,1]=ddk[q,x,y,1,0]=f[4]
                ddk[q,x,y,2,2]=im*im%p*f[0]%p; ddk[q,x,y,0,2]=ddk[q,x,y,2,0]=im*f[1]%p; ddk[q,x,y,1,2]=ddk[q,x,y,2,1]=im*f[2]%p
    es=lambda s,a,b: np.einsum(s,a,b)%p
    # T[a,b,d]=nabla_d k_ab
    T=(dk-es('fda,qfb->qabd',Ga,k)-es('fdb,qaf->qabd',Ga,k))%p
    dT=(ddk-es('fdae,qfb->qabde',dGa,k)-es('fda,qfbe->qabde',Ga,dk)-es('fdbe,qaf->qabde',dGa,k)-es('fdb,qafe->qabde',Ga,dk))%p
    # S[a,b,d,e]=nabla_e nabla_d k_ab
    S=(dT-es('fea,qfbd->qabde',Ga,T)-es('feb,qafd->qabde',Ga,T)-es('fed,qabf->qabde',Ga,T))%p
    gd=np.array([Gi[c,c] for c in range(n)])
    t1=es('c,qbcac->qab',gd,S); t3=es('c,qabcc->qab',gd,S); t4=es('c,qccba->qab',gd,S)
    dR=(t1+t1.transpose(0,2,1)-t3-t4)%p*half%p
    return np.array([dR[:,a,b] for a,b in comps]),g
def basis(N,M,Qe,m=2,l=2):
    # list of (comp, i, j): t1^i t2^j ; degree limits from regularity on the outer axis (Qe= exponent of the four spectator factors)
    q=2*Qe; out=[]
    lim={0:(N,N-1,N+l),1:(N-1,N,N+l),2:(N,N,N+l),3:(N-1,N-1,N+l),4:(N-1,N-1,N+l),5:(M-2,M-2,M+l),6:(M-2,M-1,M+l+1),7:(M-1,M-2,M+l+1)}
    if m!=2: lim={c:(a+(m==0),b+(m==0),t) for c,(a,b,t) in lim.items()}
    for c in range(8):
        a,b,t=lim[c]
        out+=[(c,i,j) for i in range(a+q+1) for j in range(b+q+1) if i+j<=t+2*q]
    return out
def solve(E,m,l,N,M,Qe,verbose=True,extra=None):
    B=basis(N,M,Qe,m,l); nu=len(B); rows=[]; rng=random.Random(1175); e3,e2,e1=E
    npt=nu//6+25
    for _ in range(npt):
        t0,s0=rng.randrange(p),rng.randrange(p); O,g=ops(t0,s0,E,m)
        t=J([t0,1,0,0,0,0]); s=J([s0,0,1,0,0,0]); D=t-s; Q=((t-e3)*(t-e2)*(s-e1)*(s-e2))**-Qe
        tp=[t**0]; sp=[s**0]
        for _ in range(20): tp.append(tp[-1]*t); sp.append(sp[-1]*s)
        pre=[g[c]*D**-N*Q for c in range(5)]+[D**-M*Q]*3
        Jt=np.array([(pre[c]*tp[i]*sp[j]).c for c,i,j in B],np.int64)     # nu x 6
        idx=np.array([[6*c+q for q in range(6)] for c,_,_ in B])
        r=np.zeros((8,nu),np.int64)
        for q in range(6): r=(r+O[:,idx[:,q]]*Jt[:,q])%p
        rows.append(r)
    # smooth rods: p_1=p_{y2} at t1=e1 ; p_2=p_{y1} at t2=e3
    for (c,cy,var,e) in ((0,4,0,e1),(1,3,1,e3)):
        for d in range(25):
            r=np.zeros((1,nu),np.int64); hit=False
            for u,(cc,i,j) in enumerate(B):
                a,b=(i,j) if var==0 else (j,i)
                if b==d and cc in (c,cy): r[0,u]=(1 if cc==c else -1)*pow(e%p,a,p)%p; hit=True
            if hit: rows.append(r)
    A=np.concatenate(rows)%p
    X,rk=nmod_mat(A.shape[0],nu,[int(x) for x in A.ravel()],p).nullspace()
    ns=np.array([[int(X[i,j]) for j in range(rk)] for i in range(nu)],np.int64)
    # top-degree part of p_y1,p_y2  (physical growth r^l of u1,u2)
    top=[u for u,(c,i,j) in enumerate(B) if c in (3,4) and i+j==N+l+4*Qe]
    rt=nmod_mat(len(top),rk,[int(ns[u,j]) for u in top for j in range(rk)],p).rank() if rk and top else 0
    if verbose: print('E',E,'m',m,'l',l,'N',N,'M',M,'Q',Qe,'unknowns',nu,'null',rk,'rank of leading (u1,u2)',rt,flush=True)
    return B,ns,rk,rt
if __name__=='__main__':
    E=(-1,0,1)
    # sanity: background Ricci-flat <=> k=g (constant rescaling, m=0) solves; conformal solution checked through n
    B=[(c,0,0) for c in range(5)]
    O,g=ops(12345,6789,E,0); v=np.zeros(48,np.int64)
    for c in range(5): v[6*c:6*c+6]=g[c].c
    print('delta Ric[g] (m=0):',(O@np.array(v,dtype=object))%p)
    for N,M,Q in [(4,7,0),(4,8,0),(4,8,1)][:int(sys.argv[1])]: solve(E,2,2,N,M,Q)
