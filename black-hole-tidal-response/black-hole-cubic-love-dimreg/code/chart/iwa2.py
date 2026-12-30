"""All-orders theorem, explicit exact check.  exp(i eps f o R_n) = k b  (k: real Hamiltonians; b: i*real zero mode + negative modes),
 v=-2 d_x beta.  Exact arithmetic over Q(i)[t1,t2]/(deg 3): 2-jet of the base point n(t)=exp(t.A)e_3, so Laplacian_n = d_t1^2+d_t2^2 at 0.
 Verifies Lap v+(p e^v)_xx=2 through O(eps^4) for generic polynomial f."""
import sys,random
from flint import fmpq,fmpq_poly
X=fmpq_poly([0,1]);q=1-X*X;Z=fmpq_poly([0]);one=fmpq_poly([1])
# coefficient ring: dict (i,j,c)->fmpq_poly(x), c=0 real,1 imag
def cadd(a,b,s=1):
    r=dict(a)
    for k,v in b.items():
        t=r.get(k,Z)+v*s
        if t==0: r.pop(k,None)
        else: r[k]=t
    return r
def cmul(a,b):
    r={}
    for (i,j,c),v in a.items():
        for (k,l,d),w in b.items():
            if i+j+k+l>2: continue
            t=v*w;ky=(i+k,j+l,(c+d)%2);r[ky]=r.get(ky,Z)+(t if c+d<2 else -t)
    return {k:v for k,v in r.items() if v!=0}
cpol=lambda a,p:{k:v*p for k,v in a.items()}
cI=lambda a,s=1:{(i,j,1-c):(v*s if c==0 else v*(-s)) for (i,j,c),v in a.items()}
cbar=lambda a:{(i,j,c):(v if c==0 else -v) for (i,j,c),v in a.items()}
cd=lambda a:{k:v.derivative() for k,v in a.items() if v.derivative()!=0}
def div(a,p):
    r={}
    for k,v in a.items():
        u,w=divmod(v,p);assert w==0,'not a polynomial on the sphere';r[k]=u
    return r
def fadd(A,B,s=1):
    r=dict(A)
    for m,c in B.items():
        t=cadd(r.get(m,{}),c,s)
        if t: r[m]=t
        else: r.pop(m,None)
    return r
fs=lambda A,s:{m:cpol(c,fmpq_poly([s])) for m,c in A.items()}
fI=lambda A:{m:cI(c) for m,c in A.items()}
def fmul(A,B):   # product of functions, mode m carries q^{|m|/2}e^{im th}
    r={}
    for m,a in A.items():
        for l,b in B.items():
            t=cmul(a,b);e=(abs(m)+abs(l)-abs(m+l))//2
            r[m+l]=cadd(r.get(m+l,{}),cpol(t,q**e))
    return {k:v for k,v in r.items() if v}
def PB(A,B):
    r={}
    for m,a in A.items():
        for l,b in B.items():
            ax=cadd(cpol(cd(a),q),cpol(a,X*(-abs(m))));bx=cadd(cpol(cd(b),q),cpol(b,X*(-abs(l))))
            c=cI(cadd(cpol(cmul(ax,b),one*l),cpol(cmul(a,bx),one*m),-1));e=(abs(m)+abs(l)-abs(m+l))//2-1
            c=cpol(c,q**e) if e>=0 else div(c,q)
            t=cadd(r.get(m+l,{}),c)
            if t: r[m+l]=t
            else: r.pop(m+l,None)
    return r
def split(A):
    K={}
    for m,c in A.items():
        if m>0: K[m]=c;K[-m]=cbar(c)
    z={k:v for k,v in A.get(0,{}).items() if k[2]==0}
    if z: K[0]=z
    return K,fadd(A,K,-1)
def bch(K,B,order):  # coefficients of log(exp K exp B), K,B lists graded by eps order; via Dynkin through total order 4, minus linear part
    def g(*w):  # graded nested bracket [w0,[w1,[...]]]
        out=[{} for _ in range(order+1)]
        cur=w[-1]
        for y in reversed(w[:-1]):
            nx=[{} for _ in range(order+1)]
            for i in range(1,order+1):
                for j in range(1,order+1-i):
                    if y[i] and cur[j]: nx[i+j]=fadd(nx[i+j],PB(y[i],cur[j]))
            cur=nx
        return cur
    terms=[(fmpq(1,2),g(K,B)),(fmpq(1,12),g(K,K,B)),(fmpq(1,12),g(B,B,K)),(fmpq(-1,24),g(B,K,K,B))]
    out=[{} for _ in range(order+1)]
    for c,t in terms:
        for i in range(order+1): out[i]=fadd(out[i],fs(t[i],c))
    return out
def main(seed,deg,order=4,flip=False):
    random.seed(seed)
    c=lambda i,j,v:{(i,j,0):fmpq_poly([v])} if v!=0 else {}
    # n(t)=exp(M)e3 etc., M = t1*(e1 e3^T-e3 e1^T)+t2*(e2 e3^T-e3 e2^T)
    n=[c(1,0,1),c(0,1,1),cadd(cadd(c(0,0,1),c(2,0,fmpq(-1,2))),c(0,2,fmpq(-1,2)))]
    e1=[cadd(c(0,0,1),c(2,0,fmpq(-1,2))),c(1,1,fmpq(-1,2)),c(1,0,-1)]
    e2=[c(1,1,fmpq(-1,2)),cadd(c(0,0,1),c(0,2,fmpq(-1,2))),c(0,1,-1)]
    ms=[]
    for i in range(3):
        ep=cadd(e1[i],cI(e2[i]));em=cbar(ep);d={}
        if n[i]: d[0]=cpol(n[i],X)
        if em: d[1]=cpol(em,fmpq_poly([fmpq(1,2)]))
        if ep: d[-1]=cpol(ep,fmpq_poly([fmpq(1,2)]))
        ms.append(d)
    F={}
    for _ in range(5):
        t={0:{(0,0,0):fmpq_poly([fmpq(random.randint(-9,9),5)])}}
        for _ in range(random.randint(1,deg)): t=fmul(t,ms[random.randrange(3)])
        F=fadd(F,t)
    K=[{} for _ in range(order+1)];B=[{} for _ in range(order+1)]
    K[1],B[1]=split(fI(F))
    for o in range(2,order+1):
        R=bch(K,B,order)[o];K[o],B[o]=split(fs(R,fmpq(-1)))
    beta=[{(i,j,0):v for (i,j,cc),v in B[o].get(0,{}).items() for v in [v]} for o in range(order+1)]
    for o in range(1,order+1): assert all(k[2]==1 for k in B[o].get(0,{}))
    v=[None]+[{k:w.derivative()*(2 if flip else -2) for k,w in beta[o].items()} for o in range(1,order+1)]
    P=-q
    ev=[{(0,0,0):one}]
    for o in range(1,order+1):   # E'=v'E
        t={}
        for i in range(1,o+1): t=cadd(t,cpol(cmul(v[i],ev[o-i]),one*fmpq(i,o)))
        ev.append(t)
    res=[]
    for o in range(1,order+1):
        lap=v[o].get((2,0,0),Z)*2+v[o].get((0,2,0),Z)*2
        r=lap+(P*ev[o].get((0,0,0),Z)).derivative().derivative();res.append(r==0)
    print('seed',seed,'deg f<=',deg,'Toda residual zero at orders 1..%d:'%order,res,' deg_x v_k',[max((w.degree() for w in v[o].values()),default=-1) for o in range(1,order+1)],flush=True)
if __name__=='__main__': main(int(sys.argv[1]),int(sys.argv[2]),flip=len(sys.argv)>3)
