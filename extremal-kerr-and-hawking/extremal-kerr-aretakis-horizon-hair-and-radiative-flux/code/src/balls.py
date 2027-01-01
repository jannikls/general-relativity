"""Directed enclosures for scalar factors, controls and saved-data arithmetic."""
from sweep import validate
from flint import arb as A,ctx
import flint,platform,sys
print("trace",platform.system(),platform.machine(),flint.__version__)
def check(name,x):
    if not x: raise ArithmeticError(name)
def show(name,x):
    check('accuracy '+name,x.rel_accuracy_bits()>=ctx.prec-20)
    print(name,x.str(45),'relative bits',x.rel_accuracy_bits())
def agrees(name,x,y):
    # Consistency only. Symbolic equality is proved separately.
    check(name,x.overlaps(y))
def leg(x,n):
    a,b=A(1),x
    for i in range(2,n+1): a,b=b,((2*i-1)*x*b-(i-1)*a)/i
    return b,n*(a-x*b)/(1-x*x)
def saved(fn):
    with open(fn) as f:
        hdr=f.readline().split()
        validate(f,hdr)
        m,n=int(hdr[4]),int(hdr[8])
        bands={};nodes=[]
        wanted=[800*2**k for k in range(int(hdr[9]),int(hdr[10]))]
        for line in f:
            N,t,zs,ws,vs,*q=line.split()
            t=int(t)
            if A(ws)==0:
                check('previous quadrature complete',not bands or len(nodes)==n)
                bands[t]=A(0)
                nodes=[]
                continue
            z0=A(zs);tol=A('1e-35')
            lo,hi=z0-tol,z0+tol
            check('bracket',leg(4*lo-3,n)[0]*leg(4*hi-3,n)[0]<0)
            z=z0+A(0,tol)
            check('order',not nodes or nodes[-1]>z)
            nodes.append(z)
            x=4*z-3
            wt=1/(2*(1-x*x)*leg(x,n)[1]**2)
            check('weight rounding',abs(wt-A(ws))<A('1e-30'))
            wt=wt.union(A(ws))
            check('time label',abs(A(vs)*z/t-1)<A('1e-24'))
            sigma=[A(y)*(1+A(0,'1e-24'))/16 for y in q[m:2*m]]
            bands[t]+=wt*t/(z*z)*sum(y*y for y in sigma)/(2*A.pi())
            if len(nodes)==n:
                r=bands[t]*100800*A.pi()*t**7/(24816**2*127)
                check('octave ratio',r>A('0.86') and r<1)
                print("data",fn,t,r.str(19))
        check('grid complete',list(bands)==wanted and len(nodes)==n)
        if wanted==[102400,204800]:
            # Regression on printed traces only. This tolerance is half a last displayed unit.
            slope=(bands[204800]/bands[102400]).log()/A(2).log()
            check('extension ratio',abs(r-A('0.999090'))<A('5e-7'))
            check('extension slope',abs(slope+A('6.998824'))<A('5e-7'))
if len(sys.argv)<2: raise SystemExit("saved trace required")
for bits in (256,512):
    ctx.prec=bits;ctx.threads=1
    print('BEGIN',bits)
    pi=A.pi()
    H=-A(1)
    for k in range(1,6): H=H*k/2
    check('charge exact',H==-A(15)/4)
    factor=4*A(1)/32**2/4/7/H**2/pi
    show('tail',factor)
    agrees('tail normalization',factor,1/(100800*pi))
    check('off by one',not factor.overlaps(1/(100801*pi)))
    check('literal factorization',A(2)**6*3**2*5**2*7==100800)
    # Integrated squares via monomial moments of the two test polynomials
    a=[A(v) for v in [0,0,0,1,-3,3,-1]]
    b=[i*(i-1)*(i-2)*a[i] for i in range(3,7)]
    mass=sum(c/(i+1) for i,c in enumerate(a))
    norm=sum(c*d/(i+j+1) for i,c in enumerate(b) for j,d in enumerate(b))
    lower=mass**2/norm/4/2**7*3/(9216*pi)
    show('derivative bound',lower)
    agrees('bound',lower,1/(158544691200*pi))
    family=(A(45)/2)**7/(A(15)/2)**9/(7168*pi)
    agrees('family',family,243/(44800*pi))
    check('strict slack',family>lower)
    show('slack factor',family/lower)
    W0=20*(A(1)/4-A(1)/5)
    W1=20*(A(1)/5-A(1)/6)
    improved=(W0**2/7-W0*W1/8+W1**2/36)/(4**7*57600*pi)
    show('transport lower',improved)
    agrees('direct factor',improved,163/(2140353331200*pi))
    check('strict gain',improved>12*lower and improved<family)
    # Positive compact boxes, rescaled to avoid interval dependency at zero
    for i in (-20,0,20):
        M=A(2)**i*A('1.5','0.49')
        D=A(2)**(-i)*A('1.5','0.49')
        eps=A(2)**-10*A('1.5','0.49')
        check('positive leading factor',M*M.sqrt()/(eps*D.sqrt())>0)
        check('integrated squares',D/(4*pi)>0)
        check('positive endpoints',D.lower()>0 and M.lower()>0)
        check('test slack on boxes by monotonicity',(family-lower)*D.lower()**9/M.upper()**7>0)
    for a0,b0 in [(0,0),(1,3),(-7,1),(12345,-500)]:
        a,b=A(a0),A(b0)
        gap=(a*a+b*b)/(4*pi)
        check('quadratic',gap>=0)
        c=A('0','8');d=A('0','10')
        if a==0 and b==0:
            check('zero exact',gap.is_exact() and gap==0)
            cubic=2*(a*c+b*d)+gap*A('1.5','2.3')
            check('saturation',cubic.is_exact() and cubic==0)
    print('PASS sign boxes, singular and regular square samples, cubic and measure term')
    for M,D,eps,v in [(A(2),A(7)/3,A(1)/8,A(23)),(A(5)/3,A(1)/13,A(1)/256,A(700))]:
        cutoff=M*M.sqrt()/(eps*D.sqrt())
        agrees('clock',cutoff,2*M**2/(4*M*D*eps**2).sqrt())
        show('leading clock',cutoff)
        V=v/(2*M**2)
        direct=1/(7168*pi*V**7)
        agrees('physical tail',direct,H**2*factor*(2*M**2)**7/v**7)
        check('wrong power',not direct.overlaps(H**2*factor*(2*M**2)**6/v**7))
        check('shift smaller',H**2*factor/(V+3)**7<direct)
    e=A(1)/10
    eta=1-(1-2*e**2)**2
    full=2*(1+eta.sqrt())/eta.sqrt()
    show('finite Kerr inverse kappa',full)
    check('exclude finite equality',full>1/e+2)
    for path in sys.argv[1:]:saved(path)
    print("ALL PASS",bits)




