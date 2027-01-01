if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Independent calculation. Only flint. No tables or external code for the Newton search."""
from flint import acb as C, arb as R, ctx
import json,sys
ctx.threads=1
i=C(0,1)
def require(x,*s):
    if not x: raise ValueError(s)
def parameters(z,m,bh):
    if bh:
        chi=R(3900).sqrt()/625
        M=1/(1-chi**2).sqrt()
        a=M*chi
        # half horizon separation = 1, scalar Teukolsky with r_BL=rho+M
        return z/M, -i*((M+1)*z-m*a/2),i*((M-1)*z-m*a/2),7*M**2,-chi**2*z**2,C(0)
    return z/25,C(abs(m)),m-R(3900).sqrt()*z/25,1443,4*(z/25)**2,320*(z/25)**2
def rec(z,L,m,bh):
    w,p,h,K,D,E=parameters(z,m,bh)
    b=2*i*z-1
    # alpha=k^2+A*k+T, beta=-2k^2+B*k+F, gamma=k^2+D2*k+H
    q=p-2*i*z
    return (2+2*p,1+2*p,4*i*w-2*(1+p+q),
            b*(1+2*p)-p**2+2*i*w*(2*p-b)+h**2+(K+1)*w**2-L,
            2*q,(q+h)*(q-h),w)
def angular_poles(z,L,bh,N):
    # m=0 only. x=(1 - sign*cos(theta))/2, match at x=1/2
    D,E=parameters(z,0,bh)[-2:]
    pairs=[]
    for s in (-1,1):
        a,b,c=C(0),C(0),C(1)
        f,g=c,C(0)
        for k in range(N):
            a,b,c=b,c,(((k*(k+1)+D+s*E-L)*c-(2*D+s*E)*b+D*a)/(2*(k+1)**2)).mid()
            f+=c
            g+=(k+1)*c
        pairs.append((f,g))
    (f,g),(u,v)=pairs
    return (g*u+v*f).mid()
def evalpair(z,L,bh,n):
    A,T,B,F,D,H,w=rec(z,L,0,bh)
    # outgoing first-order tail seed for the *search* only
    t=1-(-4*i*w/(n+1)).sqrt()
    for k in reversed(range(1,n+1)):
        t=((H+k*(k+D))/(k*(2*k-B)-F-(T+k*(k+A))*t)).mid()
    return (F+T*t).mid(),angular_poles(z,L,bh,ctx.prec+20)
def search(bh,bits):
    ctx.prec=bits
    z=C('.5','-.1') if bh else C('.98','-.001')
    L=C(6)
    h=i*R(2)**(-(bits//2-8))
    for n in ([100,450,1600] if bh else [500,3500,18000]):
        for it in range(12):
            f,g=evalpair(z,L,bh,n)
            a,c=evalpair(z+h,L,bh,n)
            b,d=evalpair(z,L+h,bh,n)
            a,b,c,d=(a-f)/h,(b-f)/h,(c-g)/h,(d-g)/h
            det=a*d-b*c
            dz=(g*b-f*d)/det
            dl=(f*c-g*a)/det
            z,L=(z+dz).mid(),(L+dl).mid()
            if abs(dz)+abs(dl)<R(10)**(-42 if bits==256 else -81): break
        else: raise ArithmeticError('Newton')
        print(bits,'Kerr' if bh else 'soliton',n,it+1,z.str(48),L.str(44),flush=True)
    return z,L
def pad(x,r):
    return x+C(R(0,r),R(0,r))
def up(x):
    return abs(x).upper()
def angular(z,L,l,m,size,bh):
    from flint import acb_mat as Mat
    D,E=parameters(z,m,bh)[-2:]
    P=up(D)+up(E)
    start=abs(m)
    gap=2*(l+(l==start))
    require(P<gap/2 and up(L-l*(l+1))<gap/2)
    end=start+size
    g=end*(end+1)-up(L)-P
    require(g>0)
    def e(k):
        return (R(k*k-m*m)/(4*k*k-1)).sqrt()
    def entry(a,b):
        x,y=min(a,b),max(a,b)
        if x==y: val=x*(x+1)-L+D*(e(x)**2+e(x+1)**2)
        elif y==x+1: val=E*e(y)
        elif y==x+2: val=D*e(y-1)*e(y)
        else: val=C(0)
        return pad(val,P**2/g) if x>=end-2 else val
    # Direct dense solve on the full complement, with the tail enclosed.
    idx=[k for k in range(start,end) if k!=l]
    V=Mat([[entry(k,l)] for k in idx])
    U=Mat([[entry(k,j) for j in idx] for k in idx])
    ans=entry(l,l)-(V.transpose()*U.solve(V))[0,0]
    require(ans.is_finite())
    return ans
def radial(z,L,m,n,bh):
    A,T,B,F,D,H,w=rec(z,L,m,bh)
    if bh: require(A.imag<0)  # nonresonant horizon exponent
    s=(-4*i*w).sqrt()
    U=1/R(n+1).sqrt()
    c=s.real.lower()*R(9)/20
    # bound the denominator against 1+s*u over a whole input disk
    a=up(A)+up(T)*U**2
    b=up(B+A)
    d=up(D)+up(H)*U**2
    rem=up(s)*(R(1)/2+a)+U*up(F+T)
    den=s.real.lower()-c-b*U-(rem+c*a)*U**2
    nu=(2*den-U*(a+d+a*d*U**2))/(1+den*U)**2
    cost=(up(H)*U+b*up(s)+rem*(1+up(s)*U))*U/(nu*c)
    require(den>0 and nu>0 and nu*U<1 and cost<1 and c>0 and up(s)**2*U<c and 2*c*U<1,cost)
    y=1-s*U
    r=(y.rad()+c*U).upper()
    y=y.mid()
    # Disk image of alpha / (beta +/- radius), exact circle formula.
    # Near diameter cancellation use (|beta|-r)(|beta|+r).
    for k in range(n,0,-1):
        a=T+k*(A+k)
        b=k*(2*k-B)-F-a*y
        g=H+k*(D+k)
        eps=up(a)*r
        mag=abs(b)
        den=(mag-eps)*(mag+eps)
        require(mag>eps,k)
        new=g*b.conjugate()/den
        r=(new.rad()+up(g)*eps/den).upper()
        y=new.mid()
    return F+T*pad(y,r),cost
def proof(z,L,l,m,bh=False):
    R0=R(2)**-37
    h=R(2)**-61
    r=R(2)**-64
    require(z.real>abs(z.imag)+R0*2 and z.imag < -R0)
    def F(x,y):
        v,cost=radial(x,y,m,125000,bh)
        return v,angular(x,y,l,m,36,bh),cost
    p,q,cost=F(pad(z,R0),pad(L,R0))
    M=max(up(p),up(q))
    f,g,_=F(z,L)
    # A purely imaginary step to bound the analytic Jacobian.
    u,v,_=F(z+i*h,L)
    w,t,_=F(z,L+i*h)
    rem=M*h/R0/(R0-h)
    a,b,c,d=[pad(x/(i*h),rem) for x in (u-f,w-f,v-g,t-g)]
    det=abs(a*d-b*c).lower()
    require(det>0)
    inv=max((up(d)+up(b)).upper(),(up(a)+up(c)).upper())/det
    residual=max(up(f),up(g))
    step=inv*(residual/r+M*r/R0/(R0-r))
    lip=4*inv*M*r/R0/(R0-2*r)
    require(step<1 and lip<1,step,lip)
    print(l,m,*[x.str(10) for x in (cost,M,residual,det,inv,step,lip)],flush=True)
if __name__=='__main__':
    sols=[]
    for bits in (256,512):
        zs,Ls=search(False,bits)
        zk,Lk=search(True,bits)
        print('amplitude time, freq ratio, lifetime ratio',*[x.str(32) for x in (-1/zs.imag,zs.real/zk.real,zk.imag/zs.imag)],flush=True)
        sols.append((zs,Ls,zk,Lk))
    require(all(abs(a-b)<R('1e-38') for a,b in zip(*sols)))
    print('Only now reading the full-precision external centers')
    rows=[json.loads(line) for line in open(sys.argv[1])][1:]
    for row,(z,L) in [(rows[6],(zs,Ls)),(rows[16],(zk,Lk))]:
        dist=abs(z-C(*row['z']))+abs(L-C(*row['L']))
        print('center difference z + Lambda',row['case'],dist.str(8),flush=True)
        require(dist<R('1e-25'))
    for bits in [256,512]:
        ctx.prec=bits
        print(bits,'l m cost sup residual det_lower inv step/r lip')
        for row in rows[:14]:
            proof(C(*row['z']),C(*row['L']),row['l'],row['m'])
    print('PASS 28 independent infinite enclosures')
    for bits in (256,512):
        ctx.prec=bits
        print(bits,'Kerr scalar, local ingoing/outgoing residuals')
        proof(zk,Lk,2,0,True)
    rad=R(2)**-64
    zsol=pad(C(*rows[6]['z']),rad)
    zker=pad(zk,rad)
    print('Kerr center',zk.str(45),Lk.str(45))
    print('intervals at proved radii',-1/zsol.imag,zsol.real/zker.real,zker.imag/zsol.imag)
    print('PASS 2 additional local Kerr enclosures')
