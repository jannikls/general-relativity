"""Non-certifying independent double-precision test of every slab entry."""
from controls import *
import numpy as np
from scipy.special import iv,roots_legendre
def sample(width,b,k,n,cut):
    a=iv(np.arange(32)+1,b)/iv(1,b)
    states=[(p,q,l) for p in range(cut+1) for q in range(cut+1 if width==2 else 1)
            for l in range(abs(p-q),p+q+1,2) if (a[p]*a[q])**3*a[l]>=1e-15]
    assert len(states)==n
    # Analytic square root of the two-spin recoupling probabilities.
    def walk(p,q,s):
        for x,y in [(p+1,s+1),(p+1,s-1),(p-1,s+1),(p-1,s-1)]:
            if x<0 or y<abs(x-q) or y>x+q:continue
            u=min(x,p);v=min(s,y)
            t=(u+v+3)**2-(q+1)**2 if x-p==y-s else (q+1)**2-(u-v)**2
            yield x,y,t/(4*math.sqrt((x+1)*(p+1)*(s+1)*(y+1)))
    # Gauss-Legendre on the half-interval in the polar angle.
    u,w=roots_legendre(64)
    t=(u+3)*math.pi/4
    N=np.sin(np.outer(np.arange(1,2*cut+2),t))
    half=np.einsum("ij,j->i",N,w*np.sin(t)*np.exp(b*np.cos(t)))*b/(4*iv(1,b))
    full=a*np.arange(1,len(a)+1)
    @lru_cache(None)
    def row(p,q,s):
        res=defaultdict(lambda:np.zeros(2))
        u={};v={(p,s):1.}
        for j in range(2*cut+1):
            z=defaultdict(float)
            for (x,y),t in v.items():
                if x<=cut:res[x,y]+=np.array([full[j],half[j]])*t
                for X,Y,c in walk(x,q,y):z[X,Y]+=t*c
            for key,t in u.items():z[key]-=t
            u,v=v,z
        return res
    M=np.zeros((n,n,2))
    for i,(p,q,l) in enumerate(states):
        for j,(P,Q0,L) in enumerate(states):
            if width==1:M[i,j]=row(p,q,l)[P,L]
            else:
                for s in range(abs(P-q),P+q+1,2):
                    M[i,j]+=row(p,q,l)[P,s]*row(Q0,P,L)[q,s][0]
    assert np.max(abs(M-M.transpose(1,0,2)))<1e-12
    d=np.sqrt([(a[p]*a[q])**3*a[l] for p,q,l in states])
    A,H=(M*d[:,None,None]*d[None,:,None]).transpose(2,0,1)
    e,U=np.linalg.eigh(A)
    assert e[0]>-1e-14
    e=np.maximum(0,e)
    v=U[:,-1]/math.sqrt(e[-1]);p=np.einsum("i,ij,j->",v,H,v)
    z=(np.einsum("ij,j->i",H-p*A,v))/math.sqrt(p*(1-p))
    X=U[:,:-1];g=(e[:-1]/e[-1])**k
    y=(np.einsum("ij,i->j",X,z))*np.sqrt(e[:-1]**(k-1)/e[-1]**k)
    aa=y@y
    ac=math.sqrt(y@(g*y)-aa*aa)
    dd=np.linalg.eigvalsh(np.diag(g)-np.outer(y,y))[-1]
    return e[-1],p,e[-2]/e[-1],g[-1]**2,aa,ac,dd
def check():
    lines=Path('logs/slab256.log').read_text().splitlines()[:-1]
    assert len(lines)==10
    for l in lines:
        _,w,b,k,n,c,*t=l.split()
        ans=sample(int(w),int(b)/2,int(k),int(n),int(c))
        for x,i in zip(ans,[0,3,4,5,6,7,8]):
            m,M=map(float,readball(t[i]))
            assert m-5e-14<=x<=M+5e-14,(l,i,x)
    print('Independent diagonalization and binary martingale blocks agree')
if __name__=='__main__':check()
