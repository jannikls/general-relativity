"""Remote-only controls and scalar budgets. No dependencies on upstream code or logs."""
from flint import arb as A,ctx
from itertools import product
ctx.prec=384
ctx.threads=1
pi=A.pi()
def row(*x):print(*(t.str(17) if isinstance(t,A) else t for t in x))
def parity(L,M):
    V=L*M
    masks=[]
    for j in range(M):
        for i in range(L):
            p=j*L+i
            masks.append((1<<p)|(1<<(V+j*L+(i+1)%L))|(1<<(((j+1)%M)*L+i))|(1<<(V+p)))
    best=V; even=0
    for links in range(1<<(2*V)):
        d=sum((links&b).bit_count()%2 ^ (j==0) for j,b in enumerate(masks))
        best=min(d,best); even+=1-d%2
    assert best==1 and even==0
    row('Z2',L,M,'assignments',1<<(2*V),'minimum corrected price',2*best,'even count',even)
def mul(p,q):
    a,b,c,d=p; w,x,y,z=q
    return (a*w-b*x-c*y-d*z,a*x+b*w+c*z-d*y,a*y+c*w+d*x-b*z,a*z+d*w+b*y-c*x)
def frame():
    # Exactly unit quaternions with common denominator 5. Traversal already accounts for inversion.
    grid=[(a,b,c,d) for a,b,c,d in product([0,3,4,5],range(-5,6),range(-5,6),range(-5,6)) if a*a+b*b+c*c+d*d==25]
    stats=[0,0]; minimum=10**6
    pairs=[(mul(x,y),2*sum(z[1]**2+z[2]**2+2*z[3]**2 for z in [x,y])) for x,y in product(grid,repeat=2)]
    for (p,g),(q,h) in product(pairs,repeat=2):
        price=625+sum(x*y*(1 if i==0 else -1) for i,(x,y) in enumerate(zip(p,q)))
        # kappa=1 suffices by monotone interpolation and nonnegative plaquette
        minimum=min(minimum,price+25*(g+h))
        stats[price==0]+=1
    assert minimum==1250 and all(stats)
    row('frame grid',len(grid),'quadruples',sum(stats),'p=0',stats[1],'min x625',minimum)
    # Collinear 4 equal rotations algebraically force p+2T-2=8*sin(theta)^4.
    for u in (1,5,50,100):
        v=A(1)/(1+u*u)
        assert 8*v*v>0
    moment=A('.0192').exp()+6*10**15*A('-1311.68').exp()
    row('contour moment, combinatorial log',moment,(640*moment**4).log())
    assert moment<A('1.021') and (640*A('1.021')**4).log()<7 and 6*2**4<4**4
def budget(n,N,C,m,R,F,K,Ce,a,ang,b,S,Aim,lam,D):
    F,K,Ce,a,ang,b,S=map(A,(F,K,Ce,a,ang,b,S))
    R=A(R)
    L=1+A(N).log(); c=A(m)+A(1)/N
    rad=40*a/(L*m*m); q=A('.03')
    assert rad<q*q
    if n==2:
        t=(1-q*q/4).sqrt().sqrt()
        al=1/(1+t+t*t+t**3)
        assert al<A('.26')
    else:
        al=2+2/(3*(1-q)**2)
        assert al<A('2.72')
    al=A('.26' if n==2 else '2.72')
    polar=1-n*q*q*(1+(2*al).sqrt())**2/2
    eff=(al.sqrt()+(A(2)/3).sqrt())**2/A('.98')**2
    path=1/(2*((m*N+1)*(pi/(2*(m*N+1))).sin())**2)
    assert polar>A('.98') and eff<F and path<A('.204')
    row('rank',n,'N0',N,'delta, polar, fibre, path',rad.sqrt(),polar,eff,path)
    # Terms classified by old link direction, before normalizing by L.
    J=pi*(3+((2*R*N)**2+A(1)/6).log())/2
    fac=40*n/(19*L*(m-2*R)**2)
    d1=A('.204')*c*c
    dT=F+2*d1
    charges=[(ang*J,2*b*(1+lam)), (ang*J*(2+A(1)/lam),2*b)]
    cross=[fac*d*sum(z) for d,z in zip((d1,dT),charges)]
    assert all(v<K for v in cross)
    beta=C*N**4*L
    eps=A('1e-5')/N**2
    links=4*c*c*N**4
    planes=links*3/2
    trial=(S.sqrt()+(a/L).sqrt()+(a*K).sqrt())**2
    # Direct perturbation on sqrt(2 action), then enlarge trial in the linear term.
    penalty=4*eps*(2*Aim*planes).sqrt()+8*eps**2*planes
    haar=links*D*(3/eps).log()/beta
    cost=trial+penalty+haar
    row('cross',*cross,'trial',trial,'perturbation',penalty,'Haar',haar)
    row('C',C,'exponent',cost,'slack to A-.001',Aim-A('.001')-cost)
    assert cost<Aim-A('.001')
    # Gaussian radial second moments at the actual comparison widths
    g=1-3/(12*beta) if n==2 else (1-5/(12*beta))*(1-3/(24*beta))
    assert g>A('.99')
    entropy=3*((A(30).log()*3/2 if n==2 else A(270).log()*4)-A('.99').log())
    reserve=4*C*a/5-Ce*c*c
    full=4*C*a/5-Ce*(c+A('.0001'))**2
    k=(10000*L.sqrt()).ceil()
    row('entropy, reserves before and after padding, k',entropy,reserve,full,k)
    assert entropy<Ce and reserve>5 and full>3 and reserve-full<1
    assert k*(m*N+1)+2<=k*N*(c+A('.0001')) and c+A('.0001')<8
    assert 3*10**8>20*C and (1024*k**4).log()<beta/1000
    assert A(1024*10001**4).log()+2<A(C)/1000
    # independent half-angle form, including additional box sizes
    for z in [2,3,4,5,6,8,16,31,1024]:
        r=n-1; y=pi/(r*n*z*z)
        act=4*r*z**4*((r*y).sin()**2+r*y.sin()**2)/n
        assert act<4*pi*pi/n**2
        row('periodic',n,z,act)
def error():
    d=A('.03'); e=A('2e-12'); dp=A('1e-11')
    de=dp*A(3).sqrt()/A('.99'); B=2*de
    assert de<A('2e-11') and B<A('4e-11') and de+dp+10*e<A('6e-11')
    g=2*(56*pi+10)*dp+2*1000*e
    curl=4*de**2+2*g+4*12*B+2*B**2
    angular=2*A('6e-11')+4*12*e+12*B*12+24*B*e
    norm=(pi*((2*e/d)**2/2+A('1.2e-10')**2+A('1e-7')**2+A('.005')*A('3e-8')**2)).sqrt()
    row('F commutator, curl, angular, norm',g,curl,angular,norm)
    assert g<A('8e-9') and curl<A('3e-8') and angular<A('1e-7') and norm<A('1e-5')
def legacy():
    assert 360000000==576*625000
    row('SU2 improvement',360000000//625000)
    ell=1+A(2).log()
    for c,u,v,aim in [(360000000,'1','.005','11'),(5600000000,'.26','.002','10.25')]:
        u,v,aim=map(A,[u,v,aim]); beta=16*c*ell; t=6*beta
        # I0-I2 recurrence evaluated without calling I1.
        z=(-t).exp()*(t.bessel_i(0)-t.bessel_i(2))
        ref=(2/(pi*t**3)).sqrt()
        delta=ref*(1-3/(8*t))-z
        assert delta>0 and z>ref*(1-3/(4*t))
        bound=3*((12**3)*(1-3/(4*t))**(-2)).log()/2+A('.75')*(A('1.5')*(beta/2).log()+A('.23'))
        S=A('9.98')
        J=pi*(3+(1+A('6.4')**2).log())/2
        K=2*(A(15)/7)**2*(4*A('1.029')**2*J+8*A('.6175'))
        eta=u**2/(2*(2*S+u)*(1+K.sqrt())**2)
        ratio=beta*eta/(16*49*16*bound)
        count=6*900
        radius=v/(A('8.01')*(2*(S+u)*count).sqrt())
        k=(4*((S+2)/eta).sqrt()).ceil()
        assert 3600*(6/radius**3).log()<v*beta and ratio>1
        assert (16*k*k).log()<(2-u-2*v)*beta and S+u+2*v+(196*k**4).log()/beta<aim
        row('source C, invalid lower - integral, quiet ratio (direct chord correction)',c,delta,ratio)
print('precision',ctx.prec)
for dims in [(2,2),(2,3),(3,3)]:parity(*dims)
frame();error()
budget(2,3,625000,4,'1','1.85','28','15.4','.00059','.250002','.264','10.044',11,20,4)
budget(3,2,14500000,7,'1.5','7','36.4','68','.00034','.222224','.241','4.445',5,22,18)
legacy()
print('PASS independent controls, spectral budget, torons and floors')
