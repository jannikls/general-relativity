"""One-sided certificate. Run with python-flint 0.9.0, assertions enabled."""
import sys,json,time,flint
from flint import arb as R, acb as C, ctx, arb_poly, fmpq
if not __debug__: raise RuntimeError("assertions disabled")
ctx.prec=int(sys.argv[1]);ctx.threads=1
start=time.time()
def report(*args):print(*args,'sec',round(time.time()-start,2),flush=True)
report('flint',flint.__version__,'bits',ctx.prec,'threads',ctx.threads)
P=json.load(open('params.json'))
a,c,t0,m0,b,sg,q1,q2,om,v,rho,w2=[R(P[k]) for k in 'a c t0 m0 b sigma q1 q2 omega v rho width2'.split()]
pf,s,rate,cap,width=[[R(x) for x in P[k]] for k in 'fine s rate cap width'.split()]
comps=[(R(e),R(r)) for e,r in P['kernel']]
pi=R.pi();h=R(1)/2;kc=R('37.5');one=R(1)
assert all(e>0 and 0<r<a for e,r in comps) and 1<c and min(m0,t0,sg,a,b,om,q1,q2,w2,v)>0
assert all(0<=p<1 for p in pf) and pf[0]==0 and min(pf[1:])>0
assert all(0<=t<=1 for t in s) and s[0]==1 and s[6]==0 and min(rate[1:]+width+cap)>0
def upper(x):return x.upper()
def lower(x):return x.lower()
def ball(x):return R(0,upper(abs(x)))
def sqr(z):return z.sqrt(analytic=True) if isinstance(z,C) else z.sqrt()
def log(z):return z.log(analytic=True) if isinstance(z,C) else z.log()
def parts(k):
    u=k*k/(4*pi);S=m0*(1+(c-1)*u/(u+t0))
    y=k*k/(8*sqr(S)); rt=sqr(1+y*y)
    w=log(y+rt)/(2*S*y*rt)
    n=1/(2*y*(rt+y))
    return w,log(1+n)+n*n/(1+2*n)*log(1+1/n)
# For k>=kc, certify Khat >= w. Psi'=J2, so the real Lipschitz constant is 1.
def psi(q):
    m=q.mid();prec=ctx.prec;ctx.prec=max(prec,420)
    z=m*(-m*m/4).hypgeom([h],[R(1),3*h])-2*m.bessel_j(1)+ball(q-m)
    ctx.prec=prec;return z
def spectral_tail():
    rmin=min(r for e,r in comps)
    cut=R(128)/rmin
    # y=sqrt(q)J1(q), y^2+y'^2/(1-3/(4q^2)) is decreasing.
    assert 2*R(2).bessel_j(1)**2+2*(R(2).bessel_j(0)-R(2).bessel_j(1)/4)**2/(1-R(3)/16)<1
    assert 4*pi*sum(e/r for e,r in comps)*(1-5/R(128).sqrt())*cut>32*log(1+cut**2/(4*m0.sqrt()))
    assert log(1+cut**2/(4*m0.sqrt()))>2
    todo=[(kc,cut.upper())];cnt=0
    while todo:
        l,r=todo.pop();cnt+=1
        box=l.union(r)
        if 4*pi*sum(e/t*psi(t*box) for e,t in comps)/box**3>parts(box)[0]:continue
        assert r-l>R('1e-9'),(l,r)
        mid=(l+r)/2
        todo.extend([(l,mid),(mid,r)])
    report('Khat tail boxes',cnt,'cut',cut.str(12))
spectral_tail()
# Polynomial for Khat. For |k| <= 40, truncate J0 at n=59.
NT=60;coeff=[];fac=one
for i in range(NT):
    if i:fac/=-(4*i*i)
    coeff.extend([4*pi*fac*sum(e*r**(2*i+2) for e,r in comps)/((2*i+2)*(2*i+3)*(2*i+4)),R(0)])
poly=arb_poly(coeff)
assert max(40*r for e,r in comps)<11 and sum(e*r*r*pi/6 for e,r in comps)<1
err=2*abs(fac)*R(11)**(2*NT)/(4*NT**2)
assert err<R('1e-70')
def khat(z,m):
    if isinstance(z,C):
        if not abs(z)<40:return C('nan')
        # Taylor bound using exact real center, integral |J0''|<=exp(|Im|).
        d=upper(abs(z-m))
        e2=sum(e*r**4*pi/6*(r*d).exp() for e,r in comps)*d*d/2
        # Derivative truncation (k >= 1e-6 at the real center).
        assert m>R('1e-6')
        rad=ball((abs(dpoly(m))+err*10**10)*d+e2+err)
        return C(poly(m)+rad,rad)
    return poly(z)+ball(err)
dpoly=poly.derivative()
rr=[rho]*6+[R(20)]
lev=12
blurs=[[(3*R(4)**(-i),sg*sg/r**i) for i in range(1,lev+1)] for r in (rho,R(20))]
def integrands(k,m,low):
    w,e=parts(k);w=w*k/(2*pi)
    B=sqr(khat(k,m)*k/(2*pi*w)) if low else 1
    if isinstance(k,C) and low and not B.real>0:return None
    kb=k*k
    if isinstance(k,C) and not kb.real>0:return None
    d0=(-sg*sg*kb).exp()
    fine=[sum(p*(-t*kb).exp() for p,t in group) for group in blurs]
    W=[w*(1-u*B)**2 for u in s]
    costs=[W[j]/((1-pf[j])*d0+pf[j]*fine[int(j==6)]) if j or low else R(0) for j in range(7)]
    return [e*k/(2*pi)]+costs+(W if low else [])
# Validated Gauss-Legendre on k. Complex square circumscribes the disk
# with radius 4 times the panel half width. On it require modulus <1e6.
NGL=18
nodes=[R.legendre_p_root(NGL,i,weight=True) for i in range(NGL)]
sumg=[R(0) for _ in range(8)]
mom=[[R(0)]*46 for _ in range(3)]
cut0=one/2**16;cut1=R(2)**20
panels=[0,0]
def quad(l,r,low):
    m=(r+l)/2;d=(r-l)/2
    if m>6*d and (not low or d<1):
        rad=ball(4*d);box=C(m+rad,rad)
        test=integrands(box,m,low)
        if test and all(abs(x)<10**6 for x in test[:8]) and all(abs(x)*(4*d*a*R(2).sqrt()).exp()<10**6 for x in test[8:]):
            panels[int(low)]+=1
            for z,wt in nodes:
                k=m+d*z;F=integrands(k,m,low)
                for j in range(8):sumg[j]+=wt*d*F[j]
                if low:
                    # W_s = w - 2s wB + s^2 wB^2. Store three moments.
                    W=F[14];Y=sqr(khat(k,m)*k/(2*pi*W))
                    V=[W*wt*d,W*Y*wt*d,W*Y**2*wt*d]
                    t=-(k*a)**2/4;f=one
                    for i in range(46):
                        if i:f*=t/(i*i)
                        for j in range(3):mom[j][i]+=V[j]*f
            return
    assert d>R('1e-13'),(l,r)
    quad(l,m,low);quad(m,r,low)
quad(cut0,kc,True);report('low GL panels',panels[1])
quad(kc,cut1,False);report('high GL panels',panels[0])
def glerr(L):return 2*L*10**6*R(4)**(-2*NGL)*4/3
u0=cut0**2/(4*pi);U=cut1**2/(4*pi)
Smax=m0*c
# tail and head for intercept. f0 <= log(1+n)+1, f0<=2v.
E0=upper(sumg[0]+glerr(cut1)+u0*(2+log(1+Smax.sqrt()/(pi*u0)))+2*Smax/(pi*pi*U))
assert sum(e*r*r*pi/6 for e,r in comps)<1/(4*Smax) and cut0<1 and m0>1
# B<=1 for the omitted head by the integral formula for w. D>=exp(-sg^2*k^2)*(1-pf).
cost=[]
for j in range(7):
    tail=R(0)
    if j:
        al=log(R(4))/log(rr[j]);t=4*pi*sg**2
        assert al<1 and t*U>1
        # w <= 2 log(1+pi*u/sqrt(m0))/(pi*u)^2. Integrate with log(A*u).
        tail=(1-s[j])**2*8*one.exp()*t**al/(3*pf[j]*pi*pi)*U**(al-1)/(1-al)*(log(1+pi*U/m0.sqrt())+1/(1-al))
    cost.append(upper(sumg[j+1]+glerr(cut1)+u0*(sg*sg*cut0**2).exp()/(2*m0*(1-pf[j]))+tail))
    report('mark',j,'upper',cost[-1].str(14),'tail',tail.str(6))
report('E0 upper',E0.str(16),'GL error',glerr(cut1).str(6),'series',err.str(6))
# r=distance/a. Drop k outside [cut0,kc) for the negative quadratic form.
# Odd J0 partial sum lower bounds the real function by cosine Taylor.
NR=512; rr2=[2*(R(i)/NR)**2 for i in range(NR+1)]
def plus(x):return x.max(0)
K=[sum(e*plus(1-a*d.sqrt()/r)**2 for e,r in comps) for d in rr2]
K0=sum(e for e,r in comps)
# Integer outward rounding for the position planes. No binary floats for bounds.
unit=10**11
def upint(x):return int(upper(x*unit).ceil().unique_fmpz())
edges=[0,2,3,5,8,14,26]
Z=1+q1+q2+sum(om*v**i for i in range(6))
Zcost=log(Z)/a**2
def xl(x):return x*log(x) if x>0 else R(0)
planes=set();witness={}
def build(j):
    l=edges[j];end=edges[j+1] if j<6 else 26
    m=[mom[0][i]-2*s[j]*mom[1][i]+s[j]**2*mom[2][i] for i in range(46)]
    I=upper(m[0]+glerr(kc))
    lip=upper(-4*m[1]+glerr(kc)*(40*a)**2)
    assert 0<I<1 and 0<lip<100
    pol=arb_poly(m)
    W=[lower(pol(d)-glerr(kc)) for d in rr2]
    assert min(W)>0
    delta=1-pf[j]+pf[j]*3/(4*rr[j]-1)
    def loc(w):
        return (2*log(w*a/sg)-1+delta*(sg/(a*w))**2+4*pf[j]*log(rr[j])/3)/b,1/(2*b*w**2)
    A,D=loc(width[j]);A2,D2=loc(w2)
    if j:
        L=rate[j]
        base=-log(om*v**(j-1)*(1-(-L).exp())/(1-(-(end-l+1)*L).exp() if j<6 else 1))
    def node(n,x,loss):
        u=x-n
        if not j:
            ll=[R(0),-log(q1),-log(q2)]
            count=((1-u)*ll[n]+u*ll[n+1])
        else:count=base+L*(x-l)
        t=(n+u**2)/x
        if j==6:
            # Drop -h. base+L(x-26) divided by x has a known supremum.
            H=(base/26).max(L)/b
            t=1-one/104
        else:H=(count+xl(u)+xl(1-u))/(b*x)
        Q=x*s[j]**2;mix=2*u/x if j==0 and n==1 else 0
        # A slope is only a proposal. All inequalities re-evaluated in Arb.
        slope=max([0.]+[float((t*(W[0]-W[i])-Q*(K0-K[i]))/rr2[i]) for i in range(1,NR+1,3)])
        B=R(min(slope,float(cap[j])))
        assert B>=0
        intercept=max(upper(Q*k-t*w-B*d) for k,w,d in zip(K,W,rr2))
        intercept+=(lip+2*B)/(4*NR**2)
        return (H+A+mix*(A2-A)+b*(cost[j]+intercept+loss),D+mix*(D2-D)+2*b*B,b*Q)
    def add(triple):
        assert triple[1]>0 and triple[2]>=0
        row=tuple(upint(y) for y in triple);planes.add(row);witness[row]=j
    if j==0:
        u=one/64
        add((log(u/q1)/b+A+b*(cost[0]+u*K0),D,b*u))
    # Chord in 1/x. Only -t W can cost a positive remainder.
    for n in range(l,end):
        steps=128 if n<3 else 64 if n<8 else 32
        for i in range(1 if n==0 else 0,steps+1):
            x=R(n)+R(i)/steps
            left=(x-one/steps).max(one/64)
            add(node(n,x,I/(4*steps**2*left)))
    if j==6:add(node(26,R(26),R(0)))
    report('row',j,'I upper',I.str(10),'second derivative',lip.str(9),'planes cumulative',len(planes))
for j in range(7):build(j)
# Convex in position. Tensor trapezoids over one quadrant.
M=128
points=[R(i)/(2*M) for i in range(M+1)]
def field(x,y):
    tot=R(0)
    for e,r in comps:
        X=[a*(h-x)/r,a*(h+x)/r];Y=[a*(h-y)/r,a*(h+y)/r]
        tot+=e*(sum(plus(1-d)**4 for d in X+Y)+sum(plus(1-(p+q)/R(2).sqrt())**4 for p in X for q in Y))
    return tot
tt=0;hits=[0]*7
for i,x in enumerate(points):
    for j,y in enumerate(points[:i+1]):
        d,z=upint(x*x+y*y),upint(field(x,y))
        val,row=max((c0*unit+d0*d+q0*z,(c0,d0,q0)) for c0,d0,q0 in planes);hits[witness[row]]+=1
        tt+=val*(1 if i==j else 2)*(1 if i in (0,M) else 2)*(1 if j in (0,M) else 2)
print("active vertices per row",hits)
lam=R(fmpq(tt,(2*M*unit)**2))
total=E0+Zcost+lam
report('Zcost',Zcost.str(14),'lambda upper',lam.str(15),'TOTAL upper',total.str(16))
assert total<R('3.479151')
