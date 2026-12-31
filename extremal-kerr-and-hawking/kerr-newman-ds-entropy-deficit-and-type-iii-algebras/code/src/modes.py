"""Validated real-frequency Teukolsky scattering. Arguments: bits [R*omega].
No floating point scattering input. See the paper for all truncation bounds."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
import sys
from flint import ctx,arb as A,acb as Z,arb_mat
ctx.prec=int(sys.argv[1])
scale=int(sys.argv[2]) if len(sys.argv)>2 else 56
i=Z(0,1)
a=A(99)/100
b=(1-a*a).sqrt()
rp=1+b
def rect(r):
    h=A(0,r.upper())
    return Z(h,h)
def angular(s,m,w):
    # l=m=|s|, ground state. Approximate inverse iteration, certify by residual.
    c=a*w
    N=46 if ctx.prec==256 else 78
    n=N+2
    X=arb_mat(n,n)
    for k in range(n):
        l=m+k
        X[k,k]=A(-m*s)/(l*(l+1))
        if k:
            X[k,k-1]=X[k-1,k]=(A((l*l-m*m)*(l*l-s*s))/(4*l*l-1)).sqrt()/l
    H=X*(2*s*c)-(X*X)*(c*c)
    for k in range(n):
        l=k+m
        H[k,k]+=l*(l+1)-s*(s+1)
    E=H[0,0].mid()
    V=[A(1)]+[A(0)]*(N-1)
    for step in range(10):
        # solve rows 1:N at fixed E, normalize zeroth coefficient
        T=arb_mat(N-1,N-1)
        for k in range(1,N):
            for j in range(max(1,k-2),min(N,k+3)):
                T[k-1,j-1]=H[k,j].mid()
            T[k-1,k-1]-=E
        v=T.solve(arb_mat(N-1,1,[-H[k,0].mid() for k in range(1,N)]))
        V=[A(1)]+[v[k,0].mid() for k in range(N-1)]
        vec=arb_mat(n,1,V+[A(0)]*2)
        E=(((vec.transpose()*(H*vec))[0,0])/((vec.transpose()*vec)[0,0])).mid()
    res=H*vec-vec*E
    err=sum(abs(res[k,0]).upper() for k in range(n)).upper()
    assert E+err < (m+1)*(m+2)-s*(s+1)-2*abs(s)*c-c*c
    return E+A(0,err)+c*c-2*m*c,err
def params(u,nu,k0,L,r):
    d=1+2*u
    B0=2*(u+1)*(r-1)+2*i*(nu*r*r+k0)
    B1=2*(u+1)+4*i*nu*r
    B2=2*i*nu
    C0=2*i*nu*d*r-L
    C1=2*i*nu*d
    return B0,B1,B2,C0,C1
def integrate(u,nu,k0,L,R):
    # horizon regular f and Taylor transfers for f,f' at ordinary points
    B0,B1,B2,C0,C1=params(u,nu,k0,L,rp)
    h=b/4
    N=ctx.prec//2+25
    c=[Z(1)]
    for n in range(N):
        t=(n*(n-1)+B1*n+C0)*h*c[n]
        if n: t+=(B2*(n-1)+C1)*h*h*c[n-1]
        c.append(-t/((n+1)*(2*b*n+B0)))
    # induction for subsequent coefficients; first two tail entries <= M/2
    assert (h*(1+abs(B1)/N+abs(C0)/N**2)+h*h*(abs(B2)/N+abs(C1)/N**2))/(2*b)<A(1)/2
    M=maxupper(c[-2:])
    f=sum(c)+rect(3*M)
    fp=(sum(k*v for k,v in enumerate(c))+rect(3*(N+6)*M))/h
    r=rp+h
    steps=0
    while R>r:
        z=r-rp
        h=min(z/8,2/abs(nu))
        last=h>=R-r
        if last: h=R-r
        D=z*(r-1+b)
        D1=2*(r-1)
        B0,B1,B2,C0,C1=params(u,nu,k0,L,r)
        n=N-1
        check=(h*(D1+abs(B0)/n)+h*h*(1+abs(B1)/n+abs(C0)/n**2)
               +h**3*(abs(B2)/n+abs(C1)/n**2))/D
        assert check<A(1)/2
        # two columns keep uncertainty in initial data out of Taylor recurrence
        v=[Z(1),Z(0)]
        t=[Z(0),Z(h)]
        for n in range(N-1):
            den=-1/(D*(n+1)*(n+2))
            p=(D1*n+B0)*(n+1)*h*den
            q=(n*(n-1)+B1*n+C0)*h*h*den
            l=(B2*(n-1)+C1)*h**3*den
            for c in (v,t):
                c.append(p*c[n+1]+q*c[n]+(l*c[n-1] if n else 0))
        def col(c):
            M=maxupper(c[-3:])
            return sum(c)+rect(3*M),(sum(k*v for k,v in enumerate(c))+rect(3*(N+6)*M))/h
        U,Up=col(v)
        V,Vp=col(t)
        f,fp=U*f+V*fp,Up*f+Vp*fp
        steps+=1
        if last: break
        r+=h
    assert last
    return f,fp,steps
def maxupper(c):
    return max(abs(v).upper() for v in c)
def infinity(u,nu,k0,L,R):
    assert abs(u)<=2 and R>50 and abs(k0)<3 and abs(L)<16
    d=1+2*u
    N=scale+20
    # T_j are the three diagonals of the Laurent residual
    def T(j,k):
        return [k*(k+1)-2*(u+1)*k-L,
          -2*k*(k+1)+2*(u+1)*k-2*i*k0*k,a*a*k*(k+1)][j]
    c=[Z(1)]
    def rem(n):
        return sum(T(j,d+n-j)*c[n-j] for j in range(3) if 0<=n-j<len(c))
    for n in range(N):
        c.append(rem(n)/(2*i*nu*(n+1)))
    # weighted Volterra estimate on [R,infinity)
    eta=sum(abs(rem(N+j))/R**(N+j) for j in range(3))
    err=2*eta/(N*(N+1-18)-180)
    H=sum(v/R**k for k,v in enumerate(c))+rect(err)
    P=sum(-k*v/R**k for k,v in enumerate(c))+rect(N*err)
    return H/R**d,(P-d*H)/R**(d+1),err
def mode(p,num):
    w=A(num)/100
    m=p
    s=-p
    lam,angular_error=angular(s,m,w)
    R=scale/w
    K0=a*a*w-a*m
    K=w*R*R+K0
    D=R*R-2*R+a*a
    data=(p,-w,-K0,lam-2*p,R)
    f,fp,steps=integrate(*data)
    g,gp,ei=infinity(*data)
    h,hp,eo=infinity(s,w,K0,lam,R)
    # Strip common phases. At this real match point |exp(i psi)| = 1.
    U=D**p*f
    Up=D**p*(fp+(p*2*(R-1)-i*K)/D*f)
    V=D**p*g
    Vp=D**p*(gp+(p*2*(R-1)-i*K)/D*g)
    W=h
    Wp=hp+i*K/D*h
    amp=abs((U*Vp-Up*V)/(U*Wp-Up*W))**2
    l=lam+s*(s+1)
    c=a*w
    B=l*l+4*c*(m-c)
    C=B*((l-2)**2+36*c*(m-c))+(2*l-1)*(96*c*c-48*c*m)+144*w*w*(1-a*a)
    G=1-amp*(B if p==1 else C)/(2*w)**(4*p)
    x=4*A.pi()*rp/b*(w-m*a/(2*rp))
    n=G/x.expm1()
    sgen=(1+n)*n.log1p()-n*n.log()-x*n
    gap=sgen-n.log1p()
    print('p',p,'100w',num,'steps',steps,'angularResidual<=',angular_error.str(5),
          'asymRelScale',ei.str(5),eo.str(5),'lambda',lam.str(28),
          'Gamma',G.str(60),'x',x.str(20),'n',n.str(22),'Sgen',sgen.str(22),'slack',gap.str(22),flush=True)
    assert G*x>0 and G<1 and n>0 and gap>0 and G.rad()<A('1e-10')
    return -x*n,sgen+x*n,sgen,n.log1p(),G,gap
if __name__=="__main__":
    for p,num in [(1,35),(2,75),(1,48),(2,93)]:
        mode(p,num)
    print('PASS',ctx.prec,scale)
