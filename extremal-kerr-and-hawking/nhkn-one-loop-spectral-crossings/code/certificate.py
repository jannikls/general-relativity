"""Independent, row-by-row certificate check. All comparisons use Arb."""
import re
from flint import ctx,arb,arb_mat
from dirac import endpoint, xpair, Unresolved
from pathlib import Path
T=Path(__file__).resolve().parent

def kerr(m,e,N=48):
    # Decoupled spin-weighted spheroidal operators at c=m/2.
    # Work in each Jacobi basis, using dense Arb multiplication and
    # positive-tail bounds. Only ground samples occur here.
    count=0
    for j in (1,2):
        l0=max(m,j)
        X=arb_mat(N+1,N+1)
        for i in range(N):
            d,f=xpair(m,j,l0+i)
            X[i,i]=d
            X[i,i+1]=X[i+1,i]=f
        var=m*j*X-(m*m)*(X*X)/4
        gap=(arb(l0+N)+arb(1)/2)**2-e-2*m*m-m*j
        assert gap>0
        def neg(penalty):
            # Forward bandwidth-two elimination.
            d=[var[i,i]+(arb(l0+i)+arb(1)/2)**2-7*arb(m*m)/4-e-(penalty if i>=N-2 else 0) for i in range(N)]
            b=[var[i,i+1] for i in range(N-1)]
            for i in range(N):
                assert d[i]<0 or d[i]>0
                if i+1<N:d[i+1]-=b[i]**2/d[i]
                if i+2<N:
                    h=var[i,i+2]
                    d[i+2]-=h*h/d[i]
                    b[i+1]-=h*b[i]/d[i]
            return sum(int(z<0) for z in d)
        lo=neg(0)
        assert lo==neg((m*j+arb(m*m)/4)**2/gap)
        count+=lo
    return count

def mixing(z,N=270):
    # Taylor expansion in p=sin^2(theta), eliminating all nonconstant rows.
    R=1+z
    c={}
    for n in range(N,0,-1):
        diag=4*(R+z)*n*(n-1)+6*R*n+2*(1-z)
        if n<N:diag-=4*R*(n+1)**2*c[n+1]
        assert diag>0
        c[n]=(z*(n-1)*(4*n-6) if n>1 else 1)/diag
    v=s=c[1]
    for n in range(2,N+1):
        v*=c[n]
        s+=v
    err=abs(z*N*(4*N-2)*v).upper()
    if not err<arb('1e-70'):raise Unresolved("Taylor residual")
    r=arb(0,err)
    pole=4*R*c[1]
    return pole+2*(1-z)*s+r,pole+r

def arc(i):
    pi=arb.pi()
    s,q=(pi*i/256).sin(),(pi*i/256).cos()
    if i==128:s,q=arb(1),arb(0)
    z=s*s
    R=1+z
    # u=arctan(s*x). Integrate cos^4(u) by Fourier expansion.
    v=s.atan()
    I=(6*v+4*(2*v).sin()+(4*v).sin()/2)/(8*s) if i else arb(2)
    loc=-(-16*398+1644*4*R*q**4*I)/2880
    we,wp=mixing(z)
    return (s,q,loc,loc-(2 if i else 3),1/R,3/(4*pi*pi*R),arb(3)/2,
            2*q/R,we,wp,12*pi/(3+z),s*(q*q+R*we))

def verify(data,primary):
    ctx.prec=448
    keys=set()
    def box(w):
        a,b=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-44',w).groups())
        assert 0<=b-a<=2
        return a,b
    def inside(pair,x):
        a,b=pair
        assert x.is_finite() and x.rad()<arb('1e-53'),(key,x)
        v=x*10**44
        assert a<=v and v<=b,(key,pair,x)
    def refine(ab,wall,k,n):
        l,r=ab
        pow2=1
        assert [wall(arb(h)/10**44) for h in (l,r)]==[k,k+1],(key,ab)
        for _ in range(n):
            l,r,pow2=2*l,2*r,2*pow2
            mid=(l+r)//2
            c=wall(arb(mid)/(10**44*pow2))
            assert c in (k,k+1)
            if c==k:l=mid
            else:r=mid
        return arb(l+r,r-l)/(2*10**44*pow2)
    for line in data.decode().splitlines():
        bits=line.split()
        kind=bits[0]
        j={'arc':2,'sample':3,'cut':4}[kind]
        key=(kind,*map(int,bits[1:j]))
        assert key not in keys
        keys.add(key)
        boxes=list(map(box,bits[j:]))
        if kind=='arc':
            vals=arc(key[1])
        elif kind=='cut':
            _,m,k,h=key
            t=refine(boxes[0],lambda u:endpoint(m,u,arb(h)/4,N=m+66),k,64)
            s=(t/(1-t)).sqrt()
            vals=(t,s,(1-s*s).sqrt(),s.asin())
            if key[1:] in primary:
                for a,b in zip(primary[key[1:]],vals):assert a.overlaps(b)
        else:
            _,i,m=key
            t=arb(i)/128
            D=refine(boxes[0],lambda E:kerr(m,E) if i==64 else endpoint(m,t,E,56),0,40)
            assert D>0 or D<0
            vals=(D,D-arb(1)/4,arb(1)/2+(D.sqrt() if D>0 else 0),(-D).sqrt() if D<0 else arb(0))
        for pair,x in zip(boxes,vals,strict=True):inside(pair,x)
    assert keys==({('arc',i) for i in range(129)}|
        {('sample',i,m) for i in range(1,65) for m in (1,2,3)}|
        {('cut',m,0,h) for m in range(1,34) for h in (0,1,9) if h<9 or m>=3}|
        {('cut',2,1,h) for h in (0,1,9)})
    print('PASS 129 arc rows including independent pole Taylor residual <1e-70')
    print('PASS all 584 outer endpoints; 100 t brackets refined by 64 halvings and 192 D samples by 40; all 2716 printed intervals')
if __name__=='__main__':
    from dirac import roots
    verify((T/'certificate.txt').read_bytes(),roots()[0])
