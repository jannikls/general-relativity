"""Validated Jost shooting and Teukolsky excitation with the r* constant fixed at infinity."""
from core import *
ray=C(-1,1)
match=R(3)/2
def ode(w,A,a):
    x,d,b,v,r,t=radial(w,A,a)
    return 4*I*w*(1-a*a).sqrt(),-r-1,d,v+1+r+t,-(1+r+t)
def sabs(c):return abs(c[0])+abs(c[1])
def inflate(x,e,fac=1):return x+S([box(e),box(e*fac)])
def initial(w,A,a,g,T,n):
    z=match+ray*T
    B=abs(z).lower()
    assert ((z-1)*ray.conjugate()).real>B and (z*ray.conjugate()).real>B and abs(z-1)>B
    def series(D):
        p,L,d,F,G=D
        l=0;m=1;y=1;v=0
        for k in range(n+1):
            r=(k*(k+1)-k*(L+d-p)+F)*m+((1-k)*k+(k-1)*L+G)*l
            if k==n:return y,v,r,(-k*(k+1)+k*L+G)*m
            l,m=m,r/(p*(k+1))
            y+=m*z**(-k-1)
            v-=(k+1)*m*z**(-k-2)
    rho=R('0.00001')
    D=ode(w+box(rho),A+box(rho),a)
    p,L,d,F,G=D
    eta=-(ray*p).real
    assert eta>0 and p.imag>0
    q=(abs(ray)*(abs(L)+abs(d))+abs(ray)**2*(abs(F)+abs(G)/B))/(B*eta)
    assert q<1
    _,_,r,s=series(D)
    err=(abs(ray)**2*(abs(r)+abs(s)/B)*B**(1-n)/(eta*(1-q))).upper()
    y,v,*_=series(ode(S([w,1]),S([A,g]),a))
    fac=(1+abs(g))/rho
    return inflate(y,err/B,fac),inflate(v,err/(B*B*abs(ray)),fac)
def advance(D,z,h,y,v,N=92):
    p,L,d,F,G=D
    # polys of shifted argument z+h t. Divide equation by leading constant.
    a=z*z*(z-1)
    H=[(3*z*z-2*z)*h/a,(3*z-1)*h*h/a,h**3/a]
    b=L+d-p
    Q=[(p*z**3+b*z*z-L*z)*h/a,(3*p*z*z+2*b*z-L)*h*h/a,(3*p*z+b)*h**3/a,p*h**4/a]
    U=[(F*z+G)*h*h/a,F*h**3/a]
    # Taylor coefficients. Scale by 2^k to bound the omitted tail.
    gain=sum(abs(c)*2**(j+1) for j,c in enumerate(H))
    gain+=sum(sabs(c)*2**(j+1)/N for j,c in enumerate(Q))
    gain+=sum(sabs(c)*2**(j+2)/(N*(N-1)) for j,c in enumerate(U))
    assert gain<1
    t=[S([0]),S([0]),y,v*h]
    for k in range(2,N+1):
        m=k-1
        e=(H[0]*(m*(m-1))+Q[0]*m)*t[-1]+(H[1]*((m-1)*(m-2))+Q[1]*(m-1)+U[0])*t[-2]
        e+=(H[2]*((m-2)*(m-3))+Q[2]*(m-2)+U[1])*t[-3]+Q[3]*(m-3)*t[-4]
        t.append(-e/(m*k))
    err=max((sabs(t[-1-i])/2**i).upper() for i in range(4))
    return inflate(sum(t),err),inflate(sum(k*x for k,x in enumerate(t[2:])),err*(N+2))/h
def shoot(w,A,a,g,T=48,n=72):
    ctx.cap=2
    y,v=initial(w,A,a,g,T,n)
    D=ode(S([w,1]),S([A,g]),a)
    t=R(T)
    while t>0:
        z=match+ray*t
        dt=min(t,(min(abs(z).lower(),abs(z-1).lower(),R(30))/20).mid())
        if dt<t and t-dt<R('0.00001'):dt=t/2
        u=(t-dt).mid()
        f,j=advance(D,z,ray*(u-t),S([1]),S([0]))
        l,k=advance(D,z,ray*(u-t),S([0]),S([1]))
        y,v=f*y+l*v,j*y+k*v
        t=u
    return y,v
def horizon(w,A,a,g,N=290):
    ctx.cap=2
    D=radial(S([w,1]),S([A,g]),a)
    x=1-1/match
    l=S([0]);m=S([1])
    y=m;v=l
    for k in range(N):
        b,c,d=abc(D,k)
        l,m=m,-(c*m+d*l)/b
        y+=m*x**(k+1)
        v+=(k+1)*m*x**k
    # simultaneous bound for value and derivative coefficients
    b,c,d,e,r,t=D
    B=(sabs(b)/N+sabs(c)/N**2)
    assert B<1
    h=(2+sabs(d)/N+sabs(e)/N**2)*x+(1+sabs(r)/N+sabs(t)/N**2)*x*x
    q=R('0.89')
    assert h<q*(1-B)
    # geometric decay every two terms
    E=max((sabs(l)*x**(N-1)).upper(),(sabs(m)*x**N).upper())
    return inflate(y,2*E/(1-q)),inflate(v,2*E*((N+2)/(1-q)+2/(1-q)**2)/x)/(match*match)
def factor(w,A,a,g,detail=False):
    H,H1=horizon(w,A,a,g)
    U,U1=shoot(w,A,a,g,80,112) if a.real>R(".91") else shoot(w,A,a,g)
    d=radial(w,A,a)[1]
    h=(1-a*a).sqrt()
    r=1-h+2*h*match
    x=1-1/match
    pref=(I*w*r).exp()*C(2*h*match)**(3+2*I*w)*C(x)**((1+d)/2)
    delta=4*h*h*match*(match-1)
    det=H*U1-U*H1
    if detail:print([x.str(10) for x in (H[0],H1[0],U[0],U1[0],det[0],det[1])])
    assert det[0].contains(0) and abs(det[0])<R('1e-8')
    Wp=pref**2/(2*h*delta)*det[1]
    B=I*(H[0]/U[0])/Wp
    assert B.is_finite()
    return B
