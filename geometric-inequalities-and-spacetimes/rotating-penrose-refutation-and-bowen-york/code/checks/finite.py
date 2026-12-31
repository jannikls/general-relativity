"""Fresh compactified elliptic validation, consumes decimals only. Python-flint."""
from integrity import T
from flint import arb as A, arb_mat as Mat, ctx
from math import factorial
from functools import lru_cache
import sys
ctx.prec=220
def ball(x): return A(0,abs(x).upper())
def show(x): return x.str(31)
def loss(d,n): return (A.pi()*d/(4*n))**2/2
def cosine_grid(n):
    return [(A(i)/(2*n)).cos_pi() for i in range(n+1)]
@lru_cache(maxsize=3)
def radial(N,ns):
    # Evaluate by Fourier lookup on Lobatto grid, including s=0 and 1.
    # -7 i sin(2 theta) sin(2i theta) multiplies the radial derivative term.
    c=[(A(i)/ns).cos_pi() for i in range(2*ns)]
    d=[(1-c[i])/2 for i in range(ns+1)]
    H=Mat([[c[(i*k)%(2*ns)] for k in range(N)] for i in range(ns+1)])
    D2=Mat([[(8-(12+4*k*k)*d[i])*H[i,k]-A(7*k)/2*(c[(i*(k-1))%(2*ns)]-c[(i*(k+1))%(2*ns)]) for k in range(N)] for i in range(ns+1)])
    return d,H,D2
@lru_cache(None)
def basis(l,k):
    # Rodrigues, differentiated 2k times
    return [(l-2*i-2*k, A((-1)**i*factorial(2*l-2*i))/(2**l*factorial(i)*factorial(l-i)*factorial(l-2*i-2*k))) for i in range((l-2*k)//2+1)]
def row(z,modes):
    powers=[A(1)]
    for i in range(max(l for l,k in modes)):powers.append(z*powers[-1])
    return [sum(c*powers[i] for i,c in basis(l,k))*(1-z*z)**k for l,k in modes]
def check(name,perturb=False):
    data=(T/'inputs'/(name+'.in')).read_text().split()
    wave=name.startswith('wave')
    nhead=4 if wave else 3
    N,L=map(int,data[1:3])
    if wave:
        J=A(1); alpha=A(15).sqrt()*int(data[0])/20
        K=int(data[3]); assert int(name[-1])==int(data[0])
    else:
        J=A(data[0]); alpha=A(0); K=0; L*=2
        assert data[0]==name[1:]
    modes=sorted([(l,k) for l in range(L+1) for k in range(min(l//2,K)+1) if (l+k)%2==0],key=lambda p:p[1])
    m=len(modes)
    flat=list(map(A,data[nhead:]))
    assert len(flat)==m*N
    C=flat[0]; flat[0::m]=flat[m::m]+[A(0)]
    if perturb:flat[1]+=A('1e-5')
    coeff=Mat(N,m,flat)
    # Axisymmetry or simultaneous z,t reflection. t spans both signs.
    ns,nz,nt=13*(N+1),7*L,14*K
    ls=[loss(2*N+2,ns),loss(L,nz)]+([loss(2*K,nt)] if K else [])
    growth=A(1); inflation=A(1)
    for e in ls:
        assert 64*e<1
        growth/=1-e;inflation/=1-64*e
    d,Tm,Tdd=radial(N,ns)
    H=Tm*coeff
    dd=Tdd*coeff
    for i in range(ns+1):
        for h,(l,k) in enumerate(modes):
            dd[i,h]-=4*l*(l+1)*H[i,h]
    Z=cosine_grid(nz)
    if K:
        cs=[[(A(i*k)/nt).cos_pi() for k in range(K+1)] for i in range(nt+1)]
    else:cs=[[A(1)]]
    # Build small angular panels to keep peak memory down.
    lo,hi,bad=A(1),A(1),A(0)
    for start in range(0,nz+1,8 if K else 160):
        tab=[];src=[]
        for z in Z[start:start+(8 if K else 160)]:
            p=row(z,modes)
            for csrow in cs:
                tab.append([u*csrow[k] for u,(l,k) in zip(p,modes)])
                t=csrow[1] if K else A(0)
                a=1-z*z
                src.append((a*(3*J+2*alpha*z*t)**2+4*alpha**2*a*(1-t*t))/16)
        B=Mat(tab).transpose()
        values=H*B; deriv=dd*B
        for i in range(ns+1):
            v0=1+C*d[i]; d2=d[i]*d[i]; d0=2*C
            for k,force in enumerate(src):
                v=v0+d2*values[i,k]
                # Using the polynomial residual at each point, no interval division here.
                v2=v*v
                err=abs((deriv[i,k]-d0)*(v2*v2)*(v2*v)+force*d2)
                lo=lo.min(v); hi=hi.max(abs(v)); bad=bad.max(err)
    floor=lo-hi*growth*sum(ls)
    assert floor>A('.85')
    eps=bad*inflation/floor**7
    if not eps < (A('0.00005') if K else A('1e-10')):
        raise ValueError('residual too large '+show(eps))
    M=1+4*C+ball(2*eps)
    # Exact for the two constant shifts. Full Gauss in z, roots of unity in azimuth.
    nzq=2*L+3; ntq=4*K+1
    V=[sum((-1)**i*coeff[i,h] for i in range(N)) for h in range(m)]
    R=A(0)
    for idx in range(nzq):
        z,w=A.legendre_p_root(nzq,idx,weight=True)
        a=[u*v for u,v in zip(row(z,modes),V)]
        for t in range(ntq):
            val=1+C+sum(b*(A(2*t*k)/ntq).cos_pi() for b,(l,k) in zip(a,modes))
            R+=2*w*(val+ball(eps/2))**4/ntq
    base=R/4+J**2/R
    ratio=M/base.sqrt()
    gap=(M*M-base)*R**3/J**4
    print(name,'floor',show(floor),'eps',show(eps),'M',show(M),'R2',show(R),'RP',show(ratio),'C',show(gap),flush=True)
    assert gap>(A('0.83636') if not wave else 0)
    return gap,M,R,ratio
if __name__=='__main__':
    for name in sys.argv[1:] or [f.stem for f in sorted((T/'inputs').glob('j*.in'))]+['wave1','wave2']:
        check(name)
