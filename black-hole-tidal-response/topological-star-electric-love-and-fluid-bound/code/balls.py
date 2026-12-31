"""Rigorous two-ended flux matching. No native floats enter any enclosure."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sys,platform
import flint
from flint import arb as A, arb_mat as Mat, ctx, fmpq
ctx.threads=1
def rat(i,j):return A(fmpq(i,j))
z0=A(0)
def finish(vectors,x,rho,log=False):
    # For n>N, n*y_n is a convolution with row norm bounded by N at rho.
    # c is the maximum up to N, using sum of component absolute values as an upper bound.
    c=z0
    a=[z0]*len(vectors[0])
    for y in reversed(vectors):
        a=[u*x+v for u,v in zip(a,y)]
    h=A(1)
    for y in vectors:
        c=c.max(sum(t.abs_upper() for t in y)*h)
        h*=rho
    q=x/rho
    assert 0<q and q<1
    err=A(0,1)*c.abs_upper()*q**len(vectors)/(1-q)
    a=[v+err for v in a]
    if log:
        return [(a[i]-x.log()*a[i+4])/x**3 for i in range(4)]
    return a
def near(s,t,N,rho,W,V,major=False):
    # t=(r-1)/(r-s), a=(1-st)^(-3) (1-t)^2 D_t w, d=(1-st)D_t v
    d=1-s
    m=1-s*rho
    j=1-rho
    dp=1+s if major else d
    sign=1 if major else -1
    for bd in [(1+s*rho)**3/j**2,1/m,rho*(6/m**3+1/(d*m**2)),
               rho*(6*(1+s*rho)/j**2+18*s*dp/m**2)]:
        assert bd<N
    w,v=A(W),A(V)
    out=[(w,z0,v,z0)]
    a1=a2=a3=d1=w1=w2=w3=v1=v2=va=vb=ya=yb=z0
    for n in range(1,N+1):
        w1=w+s*w1
        w2=w1+s*w2
        w3=w2+s*w3
        v1=v+s*v1
        v2=v1+s*v2
        vp=vb
        va=va+v
        vb=vb+va
        a=(6*w3+v2/d)/n
        b=(6*(vb+sign*s*vp)+18*s*dp*w2)/n
        ya+=a+sign*3*s*a1+3*s*s*a2+sign*s**3*a3
        yb+=ya
        a3,a2,a1=a2,a1,a
        d1=b+s*d1
        w=yb/n
        v=d1/n
        out.append((w,a,v,b))
    w,a,v,b=finish(out,t,rho)
    z=(1-t)/(1+s*t if major else 1-s*t)
    if major:return [w,dp*dp*a/z,v/z,b]
    return [w,-d*d*a/z,v/z,-b]
def far(s,z,N,rho,mode,major=False,t=None):
    m=1-s*rho
    j=1-rho
    for bd in [1/(j*m*m),6*(1+s*rho)+rho+1,1+1/j,6/m+18*s*rho]:
        assert bd+4<N
    w=A(mode==0)
    zero=(z0,)*4
    sign=1 if major else -1
    out=[(w,sign*3*w,z0,z0)+zero]
    cache=[[z0]*5 for _ in range(2)]
    def lower(old,i):
        w,p,u,q=old
        a,b,c,d,h=cache[i]
        a=p+s*a
        b=a+s*b
        c=b+c
        d=q+d
        h=u+s*h
        cache[i]=[a,b,c,d,h]
        # coefficient n, all geometric filters fed at n-1
        return s*(a+b)+c, sign*6*s*w+u,d,6*s*h+18*s*w
    for n in range(1,N+1):
        e=n-3
        def step(rhs):
            a,b,c,d=rhs
            j=abs(e) if major else e
            k=abs(e+1) if major else e+1
            det=abs(n*(n-5)) if major else n*(n-5)
            w=(k*a+b)/det
            u=(j*c+d)/det
            return w,(6*a+j*b)/det,u,(6*c+k*d)/det
        rhs=lower(out[-1][:4],0)
        rhslog=lower(out[-1][4:],1)
        if n==5:
            a,b,c,d=rhs
            wl=sign*((e+1)*a+b)/5
            ul=sign*(e*c+d)/5
            if mode==0 and not major:
                assert wl.overlaps(-3*s*s/20) and ul.overlaps(-3*s*s*(2+3*s)/10)
            log=(wl,e*wl,ul,(e+1)*ul)
            w,u=A(mode==1),A(mode==2)
            v=(w,e*w+sign*(a+wl),u,(e+1)*u+sign*(c+ul))
        else:
            log=step(rhslog)
            v=step([a+b for a,b in zip(rhs,log)])
        out.append(v+log)
    if major:
        y=finish(out,z,rho)
        ll=-((1-s*t)*(1-t)).log()
        return [(y[i]+ll*y[i+4])*((1+s*t)/(1-t))**3 for i in range(4)]
    return finish(out,z,rho,True)
def love(s,N=180,t=None,rf=None,rn=None,raw=False,major=False):
    if t is None:t=rat(1,2)
    if rf is None:rf=rat(89,100)
    if rn is None:rn=rat(72,100)
    z=(1-t)/(1-s*t)
    a=near(s,t,N,rn,1,0,major)
    b=near(s,t,N,rn,0,1,major)
    c,e,f=[far(s,z,N,rf,i,major,t) for i in range(3)]
    if major:
        def sup(col): return sum(u.abs_upper() for u in col)
        return [24*sup(a)*sup(b)*sup(i)*sup(f) for i in (c,e)]
    H=Mat([[a[i],b[i],-e[i],-f[i]] for i in range(4)])
    if raw:
        G=Mat([[a[i],b[i],c[i],-f[i]] for i in range(4)])
        return (G.det(),H.det())
    assert not H.det().contains(0)
    return H.solve(Mat([[v] for v in c]))[2,0]
if __name__=="__main__":
    ctx.prec=256
    for i in [1,3,5,7,8]:
        for dx in [0,1,10,100,1000]:
            try:print(i,dx,love(rat(i,10)+A(0,1)*rat(dx,10**6),260).str(20),flush=True)
            except Exception as e: print(i,dx,type(e),e)

