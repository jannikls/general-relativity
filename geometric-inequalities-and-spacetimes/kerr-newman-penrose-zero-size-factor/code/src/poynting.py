"""Interval and polynomial cross-checks for charge, Dido, the KN horizon and small spin."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
from flint import arb as A, fmpq as Q,ctx, fmpq_mpoly_ctx
import flint,socket,time
ctx.threads=1
def r(a,b=1):return A(Q(a,b))
def poly():
    z,j,r0,a,m,x,d,e,N,f,v=fmpq_mpoly_ctx.get(('z','j','r','a','m','x','d','e','N','f','v')).gens()
    b=(1+z)*Q(1,2);m2=b**2+j**2
    assert (b-m2)*4==1-z**2-4*j**2 and m2*(m2-z)-j**2==(b-m2)**2
    assert 4*(m2-(z+x)*Q(1,2))-(1-x)**2==z**2+4*j**2-x**2
    # r is the Boyer-Lindquist horizon coordinate. Eliminate charge with Delta(r)=0.
    h=r0**2+a**2;s=r0**2+a**2*x**2
    e2=2*m*r0-h
    raw=(1-x**2)*(h*(4*r0*h-2*(r0-m)*a**2*(1-x**2))-2*m*h**2)+2*e2*r0*h*(1+x**2)
    assert raw-4*m*s**2==2*(a**2*m+a**2*r0-m*r0**2+r0**3)*((1-3*x**2)*s-2*x*a**2*(x-x**3))
    assert 2*(j-e)**2+N*(4*d*e-16*z*v*d**2*f)-N*(4*d*j-2*d**2*(N+8*z*v*f))==2*(j-e-d*N)**2
    print('exact polynomial residuals zero including full charge-spin branch, flux and dual slack')
def check():
    poly()
    def G(x):
        t=(2*x).sqrt()
        a=t.atan()/t
        return 3*(1+x)/(2*x)*(1-a),3*(-(1-a)+(1+x)*(a-1/(1+2*x))/2)/(2*x*x)
    lo,hi=r(1,4),r(3,4)
    for i in range(55):
        mid=(lo+hi)/2
        g,dg=G(mid)
        if dg<0:lo=mid
        else:assert dg>0;hi=mid
    assert G(lo)[1]<0<G(hi)[1] and G(A(1))[0]<1
    floor=(1+lo)*G(hi)[0]/(1+hi)
    print('stationary q^2',lo.union(hi).str(17),'q',lo.union(hi).sqrt().str(17),'G min',floor.union(G(hi)[0]).str(17),'G(1)',G(A(1))[0].str(15))
    assert floor>r(9656,10000)
    assert floor>r(9656619264667,10**13) and G(hi)[0]<r(9656619264668,10**13)
    # Dido inequalities. Near zero and pi handled analytically via the positive cotangent series.
    # Interior intervals check the independent elementary expressions, using a factored residual.
    # R=2H-tg=(t^2+t sin t cos t - 2sin^2 t)/sin^2 t.
    st=[(Q(1,8),Q(313,100))]
    n=0
    while st:
        a,b=st.pop();t=A((a+b)/2,(b-a)/2)
        s=t.sin();c=t.cos()
        if s>0 and s-t*c>0 and t-s*c>0 and t*t+t*s*c-2*s*s>0:
            n+=1;continue
        assert b-a>Q(1,10**10)
        m=(a+b)/2
        st.extend([(a,m),(m,b)])
    print('Dido interior derivative boxes',n)
    assert r(986,100)<A.pi()**2
    assert 36/(15*(1-r(36,100)/r(986,100)))<3
    assert (r(9,8)*4*r(3,4)).sqrt()<2 and (r(9,8)*8*r(3,4)).sqrt()<3
    assert (32*r(9,8)*4).sqrt()<=12 and 3*16*A(2).sqrt()<68
    assert 64+68+72*r(1,10)+12*8<236 and 4*(236*r(1,25)+88+3*r(1,25)**4)<400
    assert 1-400*r(1,25)**2<r(64015,100000)
    def horizon(a,q):
        R=1+(1-a*a-q*q).sqrt();A2=R*R+a*a
        m=1/A2.sqrt();z=q*q/A2;j=a/A2
        eps=A(2)**(-ctx.prec+30)
        def zero(v):
            assert v.contains(0) and abs(v)<eps
        zero(m*m-((1+z)/2)**2-j*j)
        assert z*z+4*j*j<1 and r(9504,10000)*(((1+z)/2)**2+j*j).sqrt()<m
        # I_k = integral_{-1}^1 mu^(2k)/(r²+a² mu²)² dmu.
        w=2*(a/R).atan()/(a*R)
        u=(2/A2+w)/(2*R*R)
        v=(w-R*R*u)/(a*a)
        y=(2-R**4*u-2*a*a*R*R*v)/a**4
        je=q*q*R*a*A2*(u+v)/4
        jk=a*((4*R*A2*A2-2*A2**2)*(u-v)-2*(R-1)*a*a*A2*(u-2*v+y))/8
        zero(jk+je-a)
        if q>0:assert 0<je<a
        print('KN M=1 a,Q',a.str(5),q.str(5),'J_EM/J',(je/a).str(13),'(m-b)/j²',((m-(1+z)/2)/j**2).str(13),'flux width < 2^',30-ctx.prec)
    for i,k in ((10,50),(5,95),(40,60),(60,75),(50,0),(1,99),(99,1)):
        horizon(r(i,100),r(k,100))
print('Host',"worker",'FLINT',flint.__FLINT_VERSION__,'python-flint',flint.__version__)
for bits in [256,512]:
    ctx.prec=bits;t=time.monotonic()
    check()
    print('POYNTING PASS',bits,'seconds %.3f'%(time.monotonic()-t),flush=True)
