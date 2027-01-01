"""Numerical models only. Decimal physical inputs are fixed as in the axis model."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
import math
from flint import arb as A, acb as C, ctx
from reconstruct import laws,ev
ctx.threads=1
def nu_est(a,s):
    # Simpson predictor used to choose trial brackets only.
    def f(t):
        w=s+t*t
        return -2*t*t*math.sqrt(2*s+t*t)*w*sum(x*(x*x+.25)/(math.exp(2*math.pi*x)+1)
                                                for x in (w-a/2,w+a/2))
    n=320
    return (5/n)/3*sum((1 if j in [0,n] else 4 if j%2 else 2)*f(5*j/n) for j in range(n+1))
def guess(fn,l,u):
    left=fn(l)
    assert left*fn(u)<0
    for _ in range(38):
        m=(l+u)/2
        if fn(m)*left>0:l=m
        else:u=m
    return round(m*10**7)
def rigorous_nu(a,s):
    # sigma = s+t^2 removes the threshold singularity
    pi=A.pi()
    def f(t,analytic):
        w=s+t*t
        r=t if s==0 else (2*s+t*t).sqrt(analytic=analytic)
        return -2*t*t*r*w*sum(x*(x*x+A(1)/4)/((2*pi*x).exp()+1) for x in (w-a/2,w+a/2))
    z=C.integral(f,0,5,abs_tol=A('1e-42'),rel_tol=A('1e-27'))
    assert z.imag.contains(0)
    B=s+25
    assert a>=0 and a<16 and B>=25
    tail=20*B**5*(-2*pi*(B-a/2)).exp()/(2*pi-5/B)
    return z.real+A(0,tail)
def bracket(fn,g):
    for w in [2,10,100,1000]:
        lo,hi=A(g-w)/10**7,A(g+w)/10**7
        r,t=fn(lo),fn(hi)
        if r<0 and t>0:return lo,hi,r,t
    raise ValueError([g,r,t])
def bisection(f,l,r):
    l,r=A(l),A(r)
    assert f(l)>0 and f(r)<0
    for i in range(138):
        t=(l+r)/2
        val=f(t)
        if val>0:l=t
        elif val<0:r=t
        else:raise ArithmeticError(val)
    assert f(l)>0 and f(r)<0
    return l.union(r)
def st(z,n=13):return z.str(n)
def work(bits):
    ctx.prec=bits
    pi=A.pi()
    h,c,G,e,eps,Ms,me=map(A,('1.054571817e-34','299792458','6.67430e-11','1.602176634e-19','8.8541878128e-12','1.98841e30','9.1093837015e-31'))
    mp=(h*c/G).sqrt()
    evkg=e/c**2
    fine=e**2/(4*pi*eps*h*c)
    Mnu=mp**2/(evkg*A('.05')*Ms)
    sol=Ms/mp
    eM=fine.sqrt()*sol
    S1=pi*(me/mp)**2*sol/fine.sqrt()
    print('bits',bits,'Mnu Me eV_per_solar_mass S0_scale eM',*(st(z) for z in [Mnu,mp**2/(me*Ms),mp**2/(evkg*Ms),1/S1,eM]))
    gp,nu=laws()['pole'][0],laws()['nu'][0]
    assert rigorous_nu(A(1),A(0)).contains(A(nu(1)))
    for ss in ('0','.1','.25','.5','1','2','3'):
        s=A(ss)
        g=guess(lambda a:nu_est(a,float(s)),.2,2*float(s)+8)
        l,u,r,t=bracket(lambda a:rigorous_nu(a,s),g)
        lam=lambda a:a/(1+a*a).sqrt()
        print('cone',ss,'alpha',st(l.union(u),10),'lambda',st(lam(l).union(lam(u)),11),'signs',st(r,5),st(t,5),flush=True)
    a=A(4)/3
    gp80=ev(gp,a*a)
    for ds in ['.003','.001','.0001','1e-6']:
        d=A(ds)
        g=guess(lambda s:nu_est(4/3,s)+float(d**4*gp80),1,16)
        l,u,r,t=bracket(lambda s:rigorous_nu(a,s)+d**4*gp80,g)
        print('decoupling',ds,st(l.union(u),10),st(l.union(u)*d*Mnu,10),'signs',st(r,5),st(t,5))
    def electron(M,d=0,q=1,printed=False):
        z=S1*M
        S=z*(1+d)**2/q
        return 3*(eM*M*(1 if printed else q)).log()-S-(16*pi**3*(z if printed else S)**2).log()
    for qs,cs in [('.99','1.688e-9'),('.992','9.932e-10'),('.995','1.278e-10'),('.998','1.449e-12'),('.999','5.723e-14')]:
        q=A(qs)
        d=(1-q*q).sqrt()
        grav=A(cs)*(d/(1-d)**2)**2
        def crit(p):return bisection(lambda M:electron(M,d,q,p)-grav.log(),20000000,1000000000)
        print('charge',qs,'axis_absT',st(grav),'code',st(crit(False),16),'printed',st(crit(True),16))
    # True minimum of the cubic in y. q2 = 1/768, q3 = 1/3840.
    y=(-2*A(nu[2])+(4*A(nu[2])**2-12*A(nu[3])*A(nu[1])).sqrt())/(6*A(nu[3]))
    maxnu=-ev(nu,y)
    nm=max(-nu(__import__('flint').fmpq(i*i,10000)) for i in range(174))
    print('nu max continuous/grid',st(maxnu),st(A(nm)))
    def schwarz(M):return (2*pi/(sol*M)**2).log()
    def dS(M,p):return (electron(M)-((A('.0665') if p==10 else A(nm))/pi**2).log())/p
    for m in ['6e7','1e8','3e8','1e9']:
        M=A(m)
        print('corner',m,*(st(x/A(10).log(),10) for x in (dS(M,10),dS(M,6),schwarz(M))))
    for p in (10,6):
        cross=bisection(lambda M:dS(M,p)-schwarz(M),60000000,1000000000)
        print('QG_cross',p,st(cross,17),'solar')
    for mass in ['1e16','1e17']:
        print('monopole',mass,st(S1*(A(mass)*10**9*evkg/me)**2*2*fine))
for bits in (256,512):work(bits)
