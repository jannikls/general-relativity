"""One serial Arb run per host. Print 60 significant digits with outward error."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import platform,sys
import flint
from flint import arb as A, fmpq as Q, ctx
from math import factorial as fac,prod
ctx.threads=1
print("worker",platform.system(),platform.machine(),sys.version.split()[0],
      'python-flint',flint.__version__,'FLINT',getattr(flint,'__FLINT_VERSION__','?'),'threads',ctx.threads)
def ck(test,*detail):
    global count
    assert test,detail
    count+=1
def match(x,y):
    err=A(x)-y
    ck(err.contains(0) and err.rad()<(1+abs(A(x)))*A(2)**(-ctx.prec+70),x,y,err)
def emit(tag,**values):
    for k,x in values.items():
        x=A(x)
        ck(x.is_finite() and x.rad()<abs(x)*A(2)**(-ctx.prec+65),tag,k,x)
        print("ball",ctx.prec,tag,k,x.str(60))
def seed(l,s,u):
    return Q((-1)**(l+s+1)*4**l*fac(l-s)*fac(l+s),fac(2*l)*fac(2*l+1))*u*prod(u*u-j*j for j in range(1,l+1))
def ode(l,s,m,x):
    # All derivatives taken before specializing terminating parameters.
    u=A(m); a,b,h=map(A,[s-l,l+s+1,1+s+m])
    z=(1-x)/2
    jet=[z.hypgeom_2f1(a+j,b+j,h+j) for j in range(3)]
    y=jet[0]; yp=-jet[1]*a*b/(2*h); ypp=jet[2]*a*(a+1)*b*(b+1)/(4*h*(h+1))
    w=x*x-1; R=u/w
    res=w*(ypp+2*R*yp+(R**2-2*x*u/w**2)*y)+2*(s+1)*x*(yp+R*y)
    res-=((u*u+2*s*u*x)/w+(l-s)*(l+s+1))*y
    match(res,0)
def connection(l,s,u):
    return (A(2)**(2*l+1)*(-2*l-1).gamma()*(l+s+1).gamma()*(l+u+1).gamma()*
            (2*l+1).rgamma()*(s-l).rgamma()*(u-l).rgamma())
def radial():
    for l in range(1,7):
        for s in range(-min(2,l),min(2,l)+1):
            for m in range(15):
                exact=seed(l,s,m)
                ck((exact==0)==(m<=l) and exact==seed(l,-s,m))
                # Test both sides of the limit. Analytic cancellation is proved in the text.
                for side in (-1,1):
                    eps=side*A(2)**(-ctx.prec+40)
                    dx=connection(A(l)+eps,s,m)-A(exact)
                    ck(dx.abs_upper()<A(2)**(-ctx.prec+80),l,s,m,dx)
                if 1+s+m>0:
                    for x in [Q(9,8),Q(7,3),Q(6)]:ode(l,s,m,A(x))
    print("radial checks",count)
def obs(n,p,s,t,tag):
    a=A(n*n-1)
    q=a*(p+1)/(p-a)
    U=1+s+t
    M=(p+q*U)/2
    T=(n*(p-q*U)/2)**2
    N=a*p*q*(1+s)*(1+t)
    J=n*N.sqrt()
    Qm=p*(p*p+a)/(p+q); Qe=q*(q*q+a)/(p+q)
    E=Qm+q*q*(s*(1+s)+t*(1+t))+Qe*((1+s)*(1+t)+s*t)
    E2=4*M*M-2*p*q*U-2*a*M-2*a*q*s*t
    match(E,E2)
    Y=(T*N).sqrt()
    kappa=(T-M*M)/N
    chi=J/M**2
    s2=2*Y/N
    sig=s2*chi**2
    K=[A(seed(2,i,n*2)) for i in range(3)]
    def mix(identity,b,v):return K[0]*(identity-b-v)+K[1]*v+K[2]*b
    KE=mix(1,(T-M*M)/a,(E-4*T)/a)
    KB=mix(1,N/a,(E-4*M*M-4*N)/a)
    KEB=mix(0,Y/a,-4*Y/a)
    match(KE,K[0]*(1+5*(3*T-M*M-E/2)/a))
    match(KB,K[0]*(1+5*(3*N+2*M*M-E/2)/a))
    match(KEB,K[0]*15*Y/a)
    det=((T-M*M)*N-Y*Y)/a**2
    match(det,(N/a)**2*(kappa-s2*s2/4))
    match(kappa,1);match(KE,KB)
    ck(det<0 and s2**2-4*kappa>0 and chi**2<A(1)/32 and KE<0)
    scale=2*M**5
    k0,kE,kB,kX=[v/scale for v in (K[0],KE,KB,-KEB)]
    if tag=="rational":
        for v,w in [(M,25),(q,9),(E,1780),(J**2,3900),(K[0],-16),(KE,-87616),
                     (KB,-87616),(KE/K[0],5476),(KEB**2,9984000000),
                     (kE,A(Q(-43808,9765625))),(s2**2,Q(256,39)),(det,Q(-203125,3))]:
            match(v,w)
    emit(tag,p=p,q=q,M=M,kappa=kappa,chi=chi,abs_sigma=sig,k_scalar=k0,k_E=kE,k_B=kB,
         abs_k_EB=kX,ratio=KE/K[0],det=det,gap=s2**2-4*kappa)
    return chi,sig,-kE,kX
def edge(n,branch):
    a=A(n*n-1); d=2*a+1
    m=d+(d*(d+1)).sqrt()
    diff=(m*m-a*(2*m+1)).sqrt()
    p=m+branch*diff
    ck(p>a)
    result=obs(n,p,A(0),A(0),"n%d%s"%(n,'high' if branch>0 else 'low'))
    x=A(1)/(n*n); t=(1-x/2).sqrt()
    match(result[0],(2*t*t-1)/(2*A(2).sqrt()*t*t*(1+t)))
    match(result[1],(2*t*t-1)/(4*t**4*(1+t)**2))
    match(result[2],-A(seed(2,0,2*n))*(1+5*m+5*m*m*(3*a+1)/d)/(2*m**5))
    match(result[3],-A(seed(2,0,2*n))*15*(a+1)/d/(2*m**3))
    return result
def global_bounds():
    # Compactify all n>=2 by t in [sqrt(7/8),1]. A single enclosing interval
    # per cell covers every intervening real value. Signs of derivatives.
    for j in range(128):
        t=A(Q(1)-Q(2*j+1,2048),Q(1,2048))
        ck(-2*t**3+3*t+2>0)
        if j<68:
            ck(-8*t**3-4*t**2+6*t+4<0,j,t)
    ck((A(7)/8).sqrt()>1-A(68)/1024)
    # Continuous gap proof, h=1+u, a>=3, monomial coefficients
    # of L^3-8(a+1)a^2*h, L=a+1+ah, in (a,u).
    coeff={}
    for i in range(4):
        for j in range(i+1):
            coeff[i,j]=A(fac(3)*2**(i-j))/(fac(j)*fac(i-j)*fac(3-i))
            if i>=2 and j<2:coeff[i,j]-=8
            ck(coeff[i,j]==0 if (i,j)==(3,0) else coeff[i,j]>0)
    print("spin gap coefficients",[(ij,int(c.unique_fmpz())) for ij,c in coeff.items()])
    upper=A(1)/32
    ck(upper.sqrt()<A(18)/100)
    C=A(16)/45*(A(9)/34)**3/3
    kbound=C*(A(15)/2+A(5)/34+A(1)/34**2)
    xbound=C*A(60)/7
    emit("bound",spin_sup=upper.sqrt(),sigma_limit=A(1)/16,k_n_ge_3=kbound,EB_n_ge_3=xbound)
    return kbound,xbound
for prec in (256,384,512):
    count=0;ctx.prec=prec
    radial()
    bound=global_bounds()
    obs(2,A(5),A(Q(2,3)),A(Q(10,3)),"rational")
    for n in (2,3,4,5,8,64,1000):
        lo=edge(n,-1);hi=edge(n,1)
        for x,y in zip(lo,hi):match(x,y)
        if n==2:ck(lo[2]>bound[0] and lo[3]>bound[1])
    print("precision",prec,"PASS",count)

