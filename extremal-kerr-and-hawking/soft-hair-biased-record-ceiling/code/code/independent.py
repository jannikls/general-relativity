"""Independent bound. Sole packet input is params.json. Use on remote workers."""
from flint import arb as R, acb as C, ctx, arb_poly, fmpq
import flint,json,sys,math
assert __debug__
ctx.prec=int(sys.argv[1]);ctx.threads=1
print('python-flint',flint.__version__,'bits',ctx.prec,'threads',ctx.threads)
pi=R.pi(); one=R(1)
def emit(tag,x):print(tag,x.str(23))
def sphere():
    floor=R('25e24'); J=R('14e9')
    assert (floor/(4*pi)).sqrt()>R('1.4e12')
    d=R('0.00032'); pad=R('0.00030'); r=1+2*pad
    delta=d*R(2).sqrt()
    assert (one/3).acos()<R('1.24')
    assert (1+1/R(3).sqrt()-delta*r)/2>R('.77')
    area=(1+12*delta*(R('1.24')/pi+delta))*r**2*(delta*r).exp()
    grad=108/R('.77')**2; lap=12*R(24).sqrt()/R('.77')**2+3*R(183)
    z=d*pad*J
    norm=(1+(366+(2*R(183).sqrt()+650/z)**2)/z**2)/(1-2/J**2)
    low=J**2/floor*(2+3*floor.log())
    high=R('3.479151')*(R('1.004')**2*R('1.0007')).root(3)
    for k in ('area','grad','lap','z','norm','low','high'): emit(k,locals()[k])
    assert grad<183 and lap<650 and area<R('1.004') and norm<R('1.0007')
    assert high<R('3.48924') and low<R('.001391152')
    emit('finite rounded-up inputs',high+R('.0014'))
    U=R('3.492')
    assert U*floor<10**26 and high+low<U
    base=4*R(3).sqrt()*pi*((8*R('1.5').exp()/pi)**2).root(3)
    emit('baseline',base); assert base>R('110.3295168')
    for s,coef,gain in [('3.492','.02348428',31539),('3.479151','.02374543',31890),('4.65461','.00991631',13317),('3.768230','.01868907',25099)]:
        u=1/R(s)**3;g=R('110.3295168')**3*u
        emit(s+' reciprocal',u);emit('ratio',g)
        assert R(coef)<u<R(coef)+R('1e-8') and gain<g<gain+1
    slack=(U**-3-R('.02348428'))*R('5e51')-R('1.5')
    emit('rectangular minimum slack',slack);assert slack>0
    assert (R('20e9')**2/floor*(2+3*floor.log()))>R('.0014')
    emit('ratio of endpoints',R('3.479151')/R('1.53795'))
    emit('H0',R('3.479151')*(R('1.02e45')**2/(16*R('.98'))).root(3))
def marks():
    # Historical uniform input: integrate density of a standard normal plus a uniform of length L.
    L=R('.32459')/R('.06162'); s=R(2).sqrt()
    def f(t,analytic):
        g=((t/s).erfc()-((t+L)/s).erfc())/2
        return -g*g.log(analytic=analytic)
    ends=[-L/2]+list(range(-2,15))
    ans=sum(C.integral(f,x,y,abs_tol=R('1e-26'),rel_tol=R('1e-26')) for x,y in zip(ends,ends[1:]))
    assert ans.imag.contains(0)
    info=2*(L.log()+(2*ans.real+R(0,R('1e-37')))/L)-(2*pi).log()-1
    full=(1+L**2/12).log(); half=(1+L**2/24).log()
    emit('uniform information',info);emit('full',full);emit('half',half)
    assert abs(info-R('1.1711129'))<R('1.36e-8') and half<info<full
    # Earlier per-mark impossibility from uniform first mark.
    print('half-dispersion REJECTED, even by true mutual information')
sphere();marks()
P=json.load(open('params.json'))
a,b,sd,m,c,t,om,v,q1,q2,width2=[R(P[k]) for k in 'a b sigma m0 c t0 omega v q1 q2 width2'.split()]
s,p,rate,width,cap=([R(u) for u in P[k]] for k in ['s','fine','rate','width','cap'])
rho=[R(P['rho'])]*6+[R(20)]
kernel=[tuple(map(R,row)) for row in P['kernel']]
assert all(0<r<a and e>0 for e,r in kernel) and m>1 and c>1 and t>0
assert all(x>4 for x in rho) and s[0]==1 and s[6]==0 and all(0<=x<=1 for x in s)
assert p[0]==0 and all(0<x<1 for x in p[1:])
assert min(width+[width2,om,q1,q2,a,b,sd])>0 and min(rate[1:])>0 and 0<v<1
# Different spectrum variables, no subtractions in n.
def root(z):return z.sqrt(analytic=True) if isinstance(z,C) else z.sqrt()
def ln(z):return z.log(analytic=True) if isinstance(z,C) else z.log()
def spectral(k):
    x=k*k;S=m*(c*x+4*pi*t)/(x+4*pi*t)
    y=root(x*x+64*S); h=ln((x+y)/(8*root(S)))
    n=32*S/(x*(x+y))
    return 32*h/(x*y),ln(1+n)+2*n*n*h/(1+2*n)
kc=R('37.5')
# Integrate J2 by its own series; interpolate Psi with |Psi''|<=1.
def F(q):
    return q**3/24*(-q*q/4).hypgeom([R('1.5')],[R('2.5'),R(3)])
def compare():
    end=R(256)
    # Psi >= 1-q^(-1/2)-2/q by integrating J1/t once more.
    q=end*min(r for e,r in kernel)
    assert q>2
    j=R(2).bessel_j(1)
    assert 2*j*j+2*(R(2).bessel_j(0)-j/4)**2*16/13<1
    L=ln(1+end*end/(4*m.sqrt()))
    assert L>2 and 4*pi*sum(e/r for e,r in kernel)*end*(1-1/q.sqrt()-2/q)>32*L
    def vals(x):return [F(x*r) for e,r in kernel]
    todo=[(kc,vals(kc),end,vals(end))];n=0;least=one
    while todo:
        l,u,h,w=todo.pop()
        lower=4*pi*sum(e/r*(min(i.lower(),j.lower())-((h-l)*r)**2/8) for (e,r),i,j in zip(kernel,u,w))/h**3
        gap=lower-spectral(l)[0]
        if gap>0:
            n+=1;least=min(least,gap.lower());continue
        assert h-l>R('1e-10'),(l,h,gap)
        z=(l+h)/2;mid=vals(z)
        todo.extend([(l,u,z,mid),(z,mid,h,w)])
    print('Khat certified leaves',n,'min gap',least.str(12))
    x=kc
    bad=4*pi*sum((R('.031131') if i==0 else e)*F(x*r)/r for i,(e,r) in enumerate(kernel))/x**3-spectral(x)[0]
    emit('point',x);emit('weak kernel gap',bad);assert bad<0
compare()
# Even polynomial in k, obtained from radial moments. Bound variation on the complex
# guard disk by the integrated absolute first derivative, independently of the series.
N=54
C0=sum(pi*e*r**2/6 for e,r in kernel)
assert C0<1/(4*m*c) and all(kc*r<10 for e,r in kernel)
trunc=C0*2*R(5)**(2*N)/math.factorial(N)**2
assert trunc<R('1e-60')
pol=arb_poly([sum(4*pi*e*r**2*(-r*r/4)**i for e,r in kernel)/
              (math.factorial(i)**2*(2*i+2)*(2*i+3)*(2*i+4)) for i in range(N)])
def K(x,rad):
    dev=trunc+rad*sum(pi*e*r**3/15*(rad*r).exp() for e,r in kernel)
    delta=R(0,dev.upper())
    val=pol(x*x)+delta
    return C(val,delta) if rad else val
order=24
rule=[R.legendre_p_root(order,i,weight=True) for i in range(order)]
fine=[[sd**2/r**i for i in range(1,15)] for r in (rho[0],rho[6])]
probs=[R(3)/4**i for i in range(1,15)]
def eval_at(k,kernelval,low):
    w,e=spectral(k)
    F=root(kernelval/w) if low else one
    g=(-sd*sd*k*k).exp()
    alt=[sum(u*(-z*k*k).exp() for u,z in zip(probs,gp)) for gp in fine]
    meas=k/(2*pi)
    costs=[meas*e]; W=[]
    for i in range(7):
        a0=1-s[i]*F
        val=meas*w*a0*a0
        W.append(val)
        costs.append(val/((1-p[i])*g+p[i]*alt[int(i==6)]) if low or i else R(0))
    return costs,W
L=R(2)**-18;H=R(2)**22
quad=[R(0)]*8; degree=47
moment=[[R(0)]*(degree+1) for i in range(7)]
def integrate(left,right,low):
    bins=[(left,right)];ok=0
    while bins:
        x,y=bins.pop()
        center=(x+y)/2;d=(y-x)/2;rad=3*d
        safe=False
        if center>2*rad:
            delta=R(0,rad)
            cs,ww=eval_at(C(center+delta,delta),K(center,rad) if low else 0,low)
            safe=all(abs(t)<10**6 for t in cs)
            if low:
                safe=safe and all(abs(t)*(a*R(2).sqrt()*rad).exp()<10**6 for t in ww)
        if not safe:
            assert d>R('1e-14'),(x,y)
            bins.extend([(x,center),(center,y)]);continue
        if low:assert rad<1 and center+rad<kc+1
        ok+=1
        for z,weight in rule:
            k=center+z*d
            cs,ww=eval_at(k,K(k,0) if low else 0,low)
            mult=weight*d
            for i,f in enumerate(cs):quad[i]+=mult*f
            if low:
                y=-(a*k)**2/4
                for j in range(7):
                    power=mult*ww[j]
                    for i in range(degree+1):
                        moment[j][i]+=power
                        power*=y/(i+1)**2
    print('accepted panels low' if low else 'accepted panels high',ok)
integrate(L,kc,True);integrate(kc,H,False)
def remainder(length):return 3*length*10**6/3**(2*order)
h0=L**2/(4*pi);u1=H**2/(4*pi)
eps=remainder(kc);epsAll=remainder(H)
E=(quad[0]+epsAll+h0*(2+ln(1+root(m*c)/(pi*h0)))+2*m*c/(pi*pi*u1)).upper()
emit('intercept',E);emit('Gauss allowance',epsAll)
Wplus=[]
for i in range(7):
    head=h0*(sd**2*L**2).exp()/(2*m*(1-p[i]))
    tail=R(0)
    if i:
        alpha=ln(R(4))/ln(rho[i]);t1=sd**2*H**2
        assert t1>1 and alpha<1
        tail=8*one.exp()*(1-s[i])**2*t1**alpha*(ln(1+pi*u1/m.sqrt())+1/(1-alpha))/(3*p[i]*pi*pi*u1*(1-alpha))
    Wplus.append((quad[i+1]+epsAll+head+tail).upper())
    emit('variance '+str(i),Wplus[i])
# Integer planes, a different distance mesh and integration mesh.
G=10**13
def up(x):return int((G*x).upper().ceil().unique_fmpz())
def pos(x):return x.max(0)
M=768
dist=[R(2)*k*k/M**2 for k in range(M+1)]
compact=[sum(e*pos(1-a*d.sqrt()/r)**2 for e,r in kernel) for d in dist]
def xlog(x):return x*ln(x) if x>0 else R(0)
edges=[0,2,3,5,8,14,26]
Z=1+q1+q2+om*(1-v**6)/(1-v)
basecost=ln(Z)/a**2
emit('normalization',basecost)
planes=[]
for j,lo in enumerate(edges):
    hi=edges[j+1] if j<6 else 26
    if j==0: weights=[one,q1,q2]
    else:
        zsum=sum((-rate[j]*h).exp() for h in range(hi-lo+1)) if j<6 else 1/(1-(-rate[j]).exp())
        weights=[om*v**(j-1)*(-rate[j]*h).exp()/zsum for h in range(hi-lo+1)]
    poly=arb_poly(moment[j])
    Y=[(poly(d)-eps).lower() for d in dist]
    I=(moment[j][0]+eps).upper()
    L2=(-4*moment[j][1]+eps*((kc+1)*a)**2).upper()
    assert min(Y)>0 and 0<I<1 and 0<L2<10
    def gaussian(tau):
        var=(a*tau)**2
        avgvar=sd**2*((1-p[j])+p[j]*3/(4*rho[j]-1))
        return (ln(var/sd**2)+4*p[j]*ln(rho[j])/3+avgvar/var-1)/b,a*a/(2*var*b)
    f,g=gaussian(width[j]);f2,g2=gaussian(width2)
    if j==0:
        q=one/64
        planes.append((up(f+ln(q/q1)/b+b*(Wplus[0]+q*compact[0])),up(g),up(b*q)))
    def plane(n,x,re):
        u=x-n
        if j==6:
            Hc=(-ln(weights[0])/26).max(rate[j])/b
            corr=R(103)/104
        else:
            Hc=(xlog(u)+xlog(1-u)-(1-u)*ln(weights[n-lo])-u*ln(weights[n+1-lo]))/(b*x)
            corr=1-u*(1-u)/x
        frac=2*u/x if j==0 and n==1 else 0
        Q=x*s[j]*s[j]
        raw=[Q*k-corr*y for k,y in zip(compact,Y)]
        # Evaluate full secant list and round the optional slope to 8 decimals.
        guess=max(0.,max(float((v-raw[0])/d) for v,d in zip(raw[1:],dist[1:])))
        slope=R(round(10**8*min(guess,float(cap[j]))))/10**8
        J=max((val-slope*d).upper() for val,d in zip(raw,dist))+(L2+2*slope)/(4*M*M)
        const=Hc+(1-frac)*f+frac*f2+b*(J+re+Wplus[j])
        angular=(1-frac)*g+frac*g2+2*b*slope
        assert angular>0 and Q>=0
        planes.append((up(const),up(angular),up(b*Q)))
    if j==6:plane(26,R(26),R(0))
    for n in range(lo,hi):
        steps=128 if n<3 else 64 if n<8 else 32
        first=2 if n==0 else 0
        for k in range(first,steps+1):
            x=R(n)+R(k)/steps
            left=R(n)+R(max(first,k-1))/steps
            plane(n,x,I/(4*steps**2*left))
    print('group',j,'I',I.str(12),'curvature',L2.str(12),'count',len(planes))
M2=160
def edge(x,y):
    tot=R(0)
    for e,r in kernel:
        left,right,bottom,top=[a*(one/2+h)/r for h in (x,-x,y,-y)]
        losses=[left,right,bottom,top]+[(u+v)/root(R(2)) for u in (left,right) for v in (bottom,top)]
        tot+=e*sum(pos(1-u)**4 for u in losses)
    return tot
total=0
for i in range(M2+1):
    for j in range(i+1):
        x=R(i)/(2*M2);y=R(j)/(2*M2)
        d=up(x*x+y*y);z=up(edge(x,y))
        peak=max(A*G+B*d+C0*z for A,B,C0 in planes)
        total+=peak*(1 if i==j else 2)*(1 if i in (0,M2) else 2)*(1 if j in (0,M2) else 2)
lam=R(fmpq(total,4*M2*M2*G*G))
emit('envelope',lam)
bound=E+lam+basecost
emit('independent upper',bound)
assert bound<R('3.479151')
print('PASS independent bound')
