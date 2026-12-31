"""Small-spin estimates, envelope, jump and Kerr enclosures."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
import flint,socket
from flint import ctx,arb as A,fmpq as Q
ctx.threads=1
def r(a,b=1):return A(Q(a,b))
def show(k,t):print(k,t.str(21))
def envelope():
    left=A(0)
    for i,(J,C) in enumerate([(100,5810),(150,5770),(200,5730),(250,5675),(305,5605),(500,5330)]):
        hd=list(map(int,TABLES['legacy'+str(i)].splitlines()[0].split()))
        assert hd[:2]==[J*10**6,C*10**5]
        c=r(C,10000)
        if i<5:
            d=c+c*c*left**2
            assert d>r(58,100)
            show('legacy interval floor',d)
        left=r(J,1000)
    for name,pair in [('timed',[316000000,622000000]),('new',[500000000,640100000]),('full',[500000000,580100000])]:
        assert list(map(int,TABLES[name].splitlines()[0].split()[:2]))==pair
    a=r(305,1000)
    assert a>r(1,4)+r(58,100)*a*a and r(1,2)>r(1,4)+r(58,400)
    a=r(58,100)
    j=r(1,2)/(1+(1-a).sqrt())
    floor=(j/(r(1,4)+j*j)).sqrt()
    assert floor>r(9417,10000)
    show('legacy share',floor)
    b=r(316,1000)
    c=r(622,1000)
    assert all(t>(r(1,2)+c*t*t)**2 for t in (b,r(1,2)))
    assert 1>2*c*(r(1,2)+c/4)
    assert c*(1+2*b*b)<1
    ratios=[(r(1,2)+c*b*b)/(r(1,4)+b*b).sqrt(),(b/(r(1,4)+b*b)).sqrt()]
    assert ratios[0]>r(9503355,10**7) and ratios[1]>r(9503834,10**7)
    for s in ratios:
        show('new share at split',s)
        assert s>r(9503,10000)
    assert r(6401,10000)-r(245,4000)>r(57,100) and r(57,100)**2>r(245,1000)
    # Strict improvement of the quadratic floor by combining B and A.
    a=r(1,160000)  # sqrt(a)=1/400
    assert 1-130*a.sqrt()>r(6401,10000)+r(3,10**12)
    assert (r(57,100)**2-r(245,1000))*a*a>r(3,10**12)
    show('combined quadratic',r(6401,10000)+r(3,10**12))
def small():
    # Lower Darboux sum on F=5, h=1/(1+(x/2.5)^2).
    G=A(0)
    n=256
    for i in range(n):
        a,b=r(2*i,n),r(2*i+2,n)
        G+=r(5,n)*a*(2+a*a).sqrt()*(1-b*b/4).sqrt()/(1+b*b)**r(3,2)
    assert 2*G**2>r(705,100)
    show('D window lower',2*G**2)
    assert 96*(1+A(1).exp())<360
    assert 2*r(6,5).log()>r(36,100) and 2*r(11,10).log()>r(19,100)
    assert Q(360,1)/Q(36,100)<=1000 and Q(360,1)/(Q(19,100)*Q(1,2))<4000
    # Disjoint regions and M_F = 36*4/delta
    assert 2*max(108,41)+36*4//2 <= 301
    assert Q(54)+Q(81,2)<=95 and Q(81,2)<=41
    assert 2*12*36*2==1728 and 1728*6==10368
    assert 51*4==204 and 10368//9*12==13824
    assert A(10368).sqrt()<102
    assert 36*A(96).sqrt()<353 and 301*8+95000<97500
    t=r(1,340)
    assert 353/A(50).sqrt()<50
    assert 24*50+204+97500//50==3354
    E=3354*t+50
    D=(800*(r(2,3)+60*t)+13824*t*t).sqrt()
    assert E<60 and D<26
    H=12000*t**3+r(3,2)*(60+26)
    assert H<130 and 130*t>r(378,1000)
    show('half E/s',E)
    show('half low moment/s',D)
    show('half loss/s',H)
    assert r(378,1000)*130**2<19**3
    show('third interpolation',(r(378,1000)*130**2).root(3))
    z=r(1,12000)
    assert 2400*z+204*z.sqrt()+975<978
    e=978*z+r(353,10)*z.sqrt()
    m=(1600*(r(2,3)+e)+13824*z).sqrt()
    assert e<r(404,1000) and m<44
    assert 12000*z**2+r(3,2)*(978+44)<1535
    assert r(3,2)*r(353,10)<53 and 1535+53*A(6000).sqrt()<6000
    assert 6000*z>r(378,1000)
    show('two thirds E upper',e)
    show('two thirds low moment/z',m)
    show('bootstrap root squared',((53+A(53**2+4*1535).sqrt())/2)**2)
def geometry():
    u=(1+A(10).sqrt())/3
    s=4*u
    v=u*(u-2)*(u-3)/100
    R=r(109,100)
    b=(-(1/(1-(s/11)**2))).exp()/50
    show('s_minus',s)
    show('jump time',2*R.log())
    show('mH increase',R*v*v/2)
    assert 0<v and 0<b<r(1,50)
    # Integrate in mu=cos(theta). x²=(1-mu²) exp(-2b(1-mu²)).
    def avg(beta,wt):
        def f(mu,analytic):
            S=1-mu**2
            X=S*(-2*beta*S).exp()
            return 1/(1+X) if wt else X
        return flint.acb.integral(f,0,1).real
    before=avg(b,False)
    after=r(2,3)
    q=16*A.pi()*v*v*avg(b,True)
    assert q>0 and before<after and q.rel_accuracy_bits()>ctx.prec//2
    show('jump Qminus, Qplus=0',q)
    show('moment increase',after-before)
    for i in [1,10,100,200,300,316,400,490,499,500]:
        j=r(i,1000)
        m=(r(1,4)+j*j).sqrt()
        chi=j/m**2
        # exact (Boyer-Lindquist t const) horizon cross section
        assert (2*m*(m+(m*m-(j/m)**2).sqrt())-1).contains(0) if i<500 else chi.contains(1)
        g=m-r(1,2)-r(622,1000)*j*j
        assert g>0 and m*m-r(1,4)-r(6401,10000)*j*j>0
        print('KERR j_milli',i,'chi',chi.str(12),'m/R',m.str(16),'linear gap',g.str(12),'cK', (1/(m+r(1,2))).str(13))
print('Host',socket.gethostname(),'flint',flint.__FLINT_VERSION__,'python-flint',flint.__version__)
for bits in [256,512]:
    ctx.prec=bits
    envelope()
    small()
    geometry()
    print('CONSTANTS PASS',bits)
