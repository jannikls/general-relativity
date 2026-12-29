"""Referee calculation. Only flint is imported from the copied vendor tree.
Exact-spin interval shooting and separate finite-depth Leaver diagnostics."""
if not __debug__: raise RuntimeError("assertions required")
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'vendor'))
from flint import acb as C, arb as R, ctx
ctx.prec=256
I=C(0,1)

def eigen(m,c,A,N=90):
    # Leaver (20)-(21), derivative propagated with respect to A
    for _ in range(14):
        v=4-A-c*c-2*(m+1)*c
        f,g=C(0),C(0)
        for k in range(N,0,-1):
            den=k*(k+5-4*c)+v+f
            f=4*k*k*(k+2+m)*c/den
            g=f*(1-g)/den
        step=(v+f)/(g-1)
        A=(A-step).mid()
        if abs(step)<R('1e-60'):return A
    raise ArithmeticError((m,c,A,step))

def shoot(target,B,C0,U,V,start,order):
    # s^3 f'' + s(-s^2+B s+C0) f' + (U s + V) f = 0.
    # March from recessive sector to target with no winding.
    s=C(start)
    f,g=C(1),C(0)
    def advance(end):
        nonlocal s,f,g
        h=end-s
        assert abs(h)<abs(s)*R('.39')
        a3=s**3
        a2=3*s*s
        a1=3*s
        b0=-a3+B*s*s+C0*s
        b1=-a2+2*B*s+C0
        b2=B-a1
        d0=U*s+V
        coeff=[C(0),C(0),f,g]
        for k in range(order-1):
            val=((a2*k+b0)*(k+1)*coeff[-1]+(k*(k-1)*a1+k*b1+d0)*coeff[-2]
                +((k-1)*(k-2+b2)+U)*coeff[-3]-(k-2)*coeff[-4])
            coeff.append((-val/(a3*(k+1)*(k+2))).mid())
        f,g=coeff[-1],C(0)
        for term in coeff[-2:1:-1]:
            g=g*h+f
            f=f*h+term
        s,f,g=end.mid(),f.mid(),g.mid()
    while s.real>24:advance(s-6)
    while s.real>abs(target)*R('1.2'):advance(3*s/4)
    advance(C(abs(target)))
    for k in range(1,11):advance(abs(target)*(I*k*target.arg()/10).exp())
    return target*g/f

def extremal(m,w,start,order):
    # x=r-1, factor exp(i w x + i (2w-m)/x) x^(4-2iw).
    # At infinity peel x^d too. Match x V'/V at x=1.
    A=eigen(m,w,C(3,2) if m==2 else C(3),order)
    t=2*I*w
    p=-2*I*(2*w-m)
    q=6-2*t
    u=4-A-w*w+2*m*w-5*t+t*p
    d=2*t-1
    outgoing=d+shoot(-t,q+2*d,-p*t,u+d*(q+d-1),-p*t*d,start,order)
    ingoing=-shoot(p,2-q,-p*t,u,-p*t*d,start,order)
    return (outgoing-ingoing).mid()

def secant(fn,x,tol,dx='1e-6'):
    y=(x+R(dx)).mid()
    a=fn(x)
    for k in range(20):
        b=fn(y)
        if abs(b)<R(tol):return y
        x,y,a=y,(y-b*(y-x)/(b-a)).mid(),b
        assert y.is_finite()
    raise ArithmeticError((x,y,a,b))

from flint import acb_mat
def box(r):return C(R(0,r),R(0,r))
def ray(target,B,C0,U,V):
    # f''=(1-B/s-C0/s^2) f' -(U/s^2+V/s^3) f
    S=180
    L=abs(U)+abs(V)/S
    contraction=abs(B)/S+abs(C0)/S**2+L/S
    assert contraction<R('.5')
    s=C(S)
    center=C(0)
    error=(2*L/S**2).upper()
    def step(end):
        nonlocal s,center,error
        h=end-s
        r=min(R(10),abs(s).lower()*R('.36')).lower()
        z=abs(s).lower()-r
        q=abs(h)/r
        assert q<R('.36') and z>0
        scale=1+abs(B)/z+(abs(C0)+abs(U))/z**2+abs(V)/z**3
        N=176
        rem=((scale*r).exp()*q**(N+1)/(1-q)).upper()
        a3=s**3
        a2=3*s*s
        a1=3*s
        b0=-a3+B*s*s+C0*s
        b1=-a2+2*B*s+C0
        b2=B-a1
        d0=U*s+V
        # Both columns through degree N+1, return derivative through N.
        def column(f,g):
            coeff=[C(0),C(0),f,g]
            for k in range(N):
                val=((a2*k+b0)*(k+1)*coeff[-1]+(k*(k-1)*a1+k*b1+d0)*coeff[-2]
                    +((k-1)*(k-2+b2)+U)*coeff[-3]-(k-2)*coeff[-4])
                coeff.append(-val/(a3*(k+1)*(k+2)))
            f,g=coeff[-1],C(0)
            for term in coeff[-2:1:-1]:
                g=g*h+f
                f=f*h+term
            return f+box(rem),g+box(rem)
        a,c=column(C(1),C(0))
        b,d=column(C(0),C(1))
        det=(h-B*(1+h/s).log()+C0*(1/end-1/s)).exp()
        base=a+b*center
        low=abs(base)-abs(b)*error
        assert low>0,(s,base,error,rem)
        value=(c+d*center)/base
        error=((value-value.mid()).abs_upper()+abs(det)*error/(abs(base)*low)).upper()
        center=value.mid()
        s=end
    while s.real>26:step(s-3)
    t=target.mid()
    while s.real>abs(t)*R('1.06'):step((s*R('.90')).mid())
    step(C(abs(t)).mid())
    for k in range(1,28):step((abs(t)*(I*k*t.arg()/27).exp()).mid())
    step(target)
    return target*(center+box(error))

def system(m,w,A):
    N=96
    v=4-A-w*w-2*(m+1)*w
    assert 2*abs(w)<3 and abs(5-4*w)+(abs(v)+1)/N+12*(1+R(m+3)/N)<N//2
    r=dr=box(R(6)/(N+1)) # derivative via one extra unit of A on tail
    for k in range(N,0,-1):
        den=k*(k+5-4*w)+v-2*(k+1)*(k+3+m)*r
        assert abs(den)>0
        r=-2*w*k/den
        dr=r*(1+2*(k+1)*(k+3+m)*dr)/den
    assert abs(-1-2*(m+3)*dr)>0
    G=v-2*(m+3)*r
    t=2*I*w
    p=-2*I*(2*w-m)
    q=6-2*t
    u=4-A-w*w+2*m*w-5*t+t*p
    d=2*t-1
    assert (-t).imag<0 and abs(p.imag)>0
    f=d+ray(-t,q+2*d,-p*t,u+d*(q+d-1),-p*t*d)+ray(p,2-q,-p*t,u,-p*t*d)
    return G,f

def certify(k):
    m,u,v=[(2,'.50346','-.7074'),(1,'.5814','-.0383'),(1,'.53885','-.1186')][k]
    w=secant(lambda y:extremal(m,y,228,158),C(u,v),'1e-57')
    A=eigen(m,w,C(3,2) if m==2 else C(3),156)
    print(k,'candidate',w.str(48),flush=True)
    X=[w,A]
    L=R('1e-9')
    h=R('1e-22')
    radius=R('1e-36')
    bounds=[abs(y).upper() for y in system(m,w+box(L),A+box(L))]
    F=system(m,*X)
    print('outer',*[x.str(6) for x in bounds],'residual',*[abs(x).str(5) for x in F],flush=True)
    cols=[]
    for i in [0,1]:
        a=system(m,*[x+int(i==j)*h for j,x in enumerate(X)])
        b=system(m,*[x-int(i==j)*h for j,x in enumerate(X)])
        cols.append([(x-y)/(2*h)+box(M*h**2/(L*(L**2-h**2))) for x,y,M in zip(a,b,bounds)])
    J=acb_mat(cols).transpose()
    inv=J.inv()
    assert abs(J[0,1])>0
    cost=max(sum(abs(inv[i,j])*(abs(F[j])+bounds[j]*radius**2/(L*(L-radius))) for j in [0,1]).upper() for i in [0,1])
    print('Rouche cost',cost.str(6),'radius',radius.str(5),flush=True)
    assert cost<radius
    print('CERTIFIED',k,(w+box(radius)).str(41),flush=True)
    return w+box(radius)

def dm(k):
    m,u,v,tr,ti=[
        (2,'.50346','-.7074','.503459950790112640722698113656611','-.707398820290845885902034827641232'),
        (1,'.5814','-.0383','.581433202453633624556341215942885','-.038255455257583069540916730127219'),
        (1,'.53885','-.1186','.538854664197711907458099785588938','-.118627904338867700993251560063174')][k]
    x=C(u,v)
    for start,order in [(168,116),(228,158)]:
        w=secant(lambda y:extremal(m,y,start,order),x,'1e-43')
        print('DM',k,start,order,w.str(48),'change',abs(w-x).str(5),flush=True)
        if start>168:assert abs(w-x)<R('1e-38')
        x=w
    root=certify(k)
    assert abs(root-w)<R("1e-34")
    err=root-C(tr,ti)
    print('component differences',k,err.str(8),flush=True)
    assert max(abs(err.real),abs(err.imag))<R('6e-34')

def leaver(m,b,P,N,K=76,div=5):
    # Leaver (25)-(27) in 2M=1 units. N is the upper cutoff.
    from math import comb
    j=(1-b*b).sqrt()/2
    v=m-b*P
    A=eigen(m,v*j,C(1 if m==2 else 3))
    h=(v/2-j*m)/b
    c0=3-I*v-2*I*h
    c1=-4+2*(2+b)*I*v+4*I*h
    c2=1-3*I*v-2*I*h
    c3=v*v*(4+2*b-j*j)-2*j*m*v+1-A+(2+b)*I*v+(4*v+2*I)*h
    c4=-1-2*v*v+I*v-(4*v+2*I)*h
    x,y,z,t=c0+1,c1+2,c2-3,c4-c2+2
    # Propagate d_N/d_(N-1) toward zero. At large N jump H rows
    # using the Newton series of e(k)=d_(N-k). The equation at n=N-1-k
    # reads G(k) Delta^2 e + B(k) Delta e + L(k)e=0. G=gamma,
    # B=beta+2 gamma, L=alpha+beta+gamma. Apply Delta^i at k=0.
    ratio=C(0)
    slope=-(x+y+z)
    bs=-(y+2*z)
    while K and N>1400:
        H=N//div
        assert H>K
        e0=ratio
        e1=1-ratio
        em=C(0)
        val=e0+H*e1
        diff=e1
        for i in range(K-1):
            n=N-1-i
            G=n*(n+z)+t
            B=-bs*n+c3+2*t
            L=-slope*n+c0+c3+t
            e2=(-((B-i*(2*n+1+z))*e1+(L+i*bs+i*(i-1))*e0+i*slope*em)/G).mid()
            val+=comb(H,i+2)*e2
            diff+=comb(H,i+1)*e2
            em,e0,e1=e0,e1,e2
        ratio=(val/(val+diff)).mid()
        N-=H
    for n in range(N-1,0,-1):
        ratio=(-(n*(n+z)+t)/(n*(y-2*n)+c3+(n*(n+x)+c0)*ratio)).mid()
    return (c3+c0*ratio).mid()

def limiting(m,b,j):
    A=eigen(m,C(m)/2,C(1 if m==2 else 3))
    z=I*(R(7*m*m-9)/4-A.real).sqrt() if m==2 else -(A.real-R(7*m*m-9)/4).sqrt()
    p=-I*(z-j-R(1)/2)
    if m==1:return p,p
    # Pole-isolated implicit equation, not used to evaluate the fraction
    t=m*I
    def T(v):return (1-2*v).gamma()**2/((R('2.5')-t-v).gamma()*(-R('1.5')-t-v).gamma())
    factor=(-2*z*((2*b).log()+(-t).log())).exp()*T(-z)/T(z)
    y=C(0)
    for _ in range(24):
        d=factor*(1+y).gamma()*(y-j+2*z).rgamma()
        for k in range(1,j+1):d/=y-k
        y=d.mid()
    return p,p-I*y

def zdm(job):
    m,j,l=job
    b=R(1)/10**l
    p,star=limiting(m,b,j)
    def f(P):return leaver(m,b,P,180*10**l,72,5)
    def g(P):return leaver(m,b,P,400*10**l,88,6)
    x=secant(f,p,'1e-22')
    w=secant(g,x,'1e-24','1e-10')
    diff=abs(x-w)
    bound=b*(40-R('.04')*(2*b).log() if m==2 else 36)
    print('ZDM',m,j,l,'w',((m-b*w)/2).str(27),'P-P0',(w-p).str(10),'P*-P0',(star-p).str(10),
          'drift',diff.str(4),'err/b',(abs(w-star)/b).str(8),'fraction',(abs(w-star)/bound).str(6),flush=True)
    assert diff<R('1e-13') and abs(w-star)<bound
    if m==2:assert R('3e-6')<abs(star-p)<R('.0005')
    if l==3 and j==0:
        plain=leaver(m,b,x,180000,0)
        print('literal vs blocked CF (180000)',m,abs(plain-f(x)).str(5),flush=True)
        assert abs(plain-f(x))<R('1e-20')

def identities():
    import sympy as sp
    r,a,w,m,A,u,s,k=sp.symbols('r a w m A u s k')
    i=sp.I
    D=r*r-2*r+a*a
    Q=1-u*u
    c=a*w
    K=(r*r+a*a)*w-a*m
    # minus the Fourier potential of (4.7), multiplied by D*Q
    pot=Q*((r*r+a*a)**2*w*w-4*a*r*w*m+a*a*m*m+2*s*i*(a*(r-1)*m-w*(r*r-a*a)))
    pot+=D*(Q*(-c*c*Q+2*s*i*w*r-2*s*c*u+s)-(m+s*u)**2)
    V=(K*K-2*i*s*(r-1)*K)/D+4*i*s*w*r-A-c*c+2*m*c
    G=c*c*u*u-2*s*c*u+s+A-(m+s*u)**2/Q
    def zero(f):
        assert sp.cancel(f)==0,f
    zero(pot-D*Q*(V+G))
    x,j,v=r/2,a/2,2*w
    zero(D-4*(x*x-x+j*j))
    zero(V-(((x*x+j*j)**2*v*v-2*j*m*v*x+j*j*m*m+i*s*(j*m*(2*x-1)-v*(x*x-j*j)))/(x*x-x+j*j)+2*i*s*v*x-j*j*v*v-A))
    h=c+((m+2)/2+k)/(1+u)-(2-m)/(2*(1-u))
    zero(Q*(h.diff(u)+h*h)-2*u*h+G.subs(s,-2)-2*k*(k+2+m)/(1+u)
         +k*(k+5-4*c)+4-A-c*c-2*(m+1)*c+2*c*(k+1)*(1+u))
    b,X=sp.symbols('b X')
    # r=1-b+X, a^2=1-b^2. Replace a*m by independent product M.
    M=sp.Symbol('M')
    t=2*i*w
    delta=X*(X-2*b)
    R0=1-b+X
    kk=(R0**2+1-b*b)*w-M
    h=2*delta.diff(X)/delta-i*kk/delta+t+k/X
    lam=A+(1-b*b)*w*w-2*M*w
    val=delta*(h*h+h.diff(X))-delta.diff(X)*h+(kk**2+4*i*(X-b)*kk)/delta-8*i*w*R0-lam
    p=-6*b-2*i*(2*(1-b)*w-M)
    zero(val-k*(p-2*b*(k-1))/X-k*(k+5-2*t-2*b*t)-4+lam+5*t*(1-b)-t*p-t*(k+1-2*t)*X)
    print('Exact Fourier, Leaver potential, angular and Laurent identities OK',flush=True)

if __name__=='__main__':
    import multiprocessing as mp
    identities()
    for k in range(3):dm(k)
    with mp.Pool(5) as pool:
        pool.map(zdm,[(m,j,l) for l in (3,5,8) for m in (1,2) for j in range(2 if m==1 else 7)],chunksize=1)
    print('All independent comparisons passed')
