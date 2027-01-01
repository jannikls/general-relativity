"""Finite tests of the geometric reductions, plus polynomial integration in Arb."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sys, flint
from flint import arb as A, arb_series as Series, arb_poly as Poly, ctx
ctx.prec=int(sys.argv[1])
ctx.threads=1
ctx.cap=6
assert ctx.prec in (256,512)
eps=A(2)**(53-ctx.prec)
print('python-flint',flint.__version__,'FLINT',flint.__FLINT_VERSION__,'prec',ctx.prec)
count=0
def eq(x,y):
    global count
    z=x-y
    assert z.contains(0) and abs(z)<eps,(x,y,z,eps)
    count+=1
def a(n,d=1): return A(n)/d
def sq(x): return x*x
def report(label):
    global count
    print(label,count,'residuals containing zero with absolute value < 2^',53-ctx.prec)
    count=0
# Rescale the phi basis by 1/r to invert the metric at t=1/r=0.
t=Series([0,1])
O=Series([0])
for j in range(1,13):
    J,P,T,C=a(j-5,3),a(3-j,5),a(-j,2),a(j-2,7)
    d=1-a(j,13)**2
    # radial derivatives computed BEFORE basis rescaling, coefficients of r^-2
    # Solve the first row of the inverse via the Schur complement.
    Gpp=d; Gzz=1+T*t
    Gtp=-2*J*d*t*t; Gtz=P*t
    it=1/(-1+C*t-Gtp**2/Gpp-Gtz**2/Gzz)
    ip=-it*Gtp/Gpp; iz=-it*Gtz/Gzz
    eq((it*(-C)+ip*(2*J*d*t)+iz*(-P))[0],C)
    eq((it*2*J*d)[0]+ip[2]*(2*d),-6*J*d)
    eq((it*(-P)+iz*(-T))[0],P)
    eq((Gzz.sqrt()*(-1+C*t-Gtz**2/Gzz))[1],C-T/2)
    eq(2*A.pi()*6*J*(2-a(2,3)),16*A.pi()*J)
report('Komar surface and conformal normalization')
for k in (1,2,3,4,7,10,19):
    M=a(k+2,k+3)
    for l in (0,1,7):
        C=[[((-4*M/k+a(l*(2*i-k+1),31)) if i==j else a(l*(i+j+1),37)) for i in range(k)] for j in range(k)]
        T=sum(C[i][i] for i in range(k))
        F=sum(z*z for row in C for z in row)
        D=sum(sq(C[i][j]+(4*M/k if i==j else 0)) for i in range(k) for j in range(k))
        alpha=(F/4+T*T/8)/(2*M*M)
        eq(T,-4*M)
        eq(alpha,1+a(2,k)+D/(8*M*M))
        if k==1 or not l: eq(alpha,1+a(2,k))
        else: assert alpha>1+a(2,k)
        ratio=(a(1,7)-a(1,10))/(a(1,5)-a(1,8))*5*alpha/96/a(8,100000)
        eq(ratio,15625*alpha/42)
        assert ratio>372
print('benchmark limit',a(15625,42).str(32),'circle',a(15625,14).str(32))
report('Scalar matrices and phasing')
# Weyl rods. Compute U and gamma in separate formal series. Gamma extraction
# is on the equator via normalized endpoint products, no finite-radius fit.
def chain(lengths,colors):
    total=sum(lengths)
    M=total/4
    k=max(colors)+1
    ends=[-total/2]
    for L in lengths: ends.append(ends[-1]+L)
    g=[[0]*len(ends) for _ in range(k)]
    for i,b in enumerate(colors):
        g[b][i]+=1
        g[b][i+1]-=1
    mu=[(1+z*z*t*t).sqrt()+z*t for z in ends]
    nu=O
    for i in range(len(ends)):
        for j in range(len(ends)):
            w=sum(g[b][i]*g[b][j] for b in range(k))+sum(b[i] for b in g)*sum(b[j] for b in g)
            if w: nu=nu-a(w,4)*((1+mu[i]*mu[j])/2).log()
    K=-2*nu[2]
    q=[(sum((b[i]*mu[i].log() for i in range(len(ends))),O))[1] for b in g]
    eq(sum(q),-4*M)
    alpha=(sum(u*u for u in q)/4+sum(q)**2/8)/(2*M*M)
    eq(K,M*M*(1+alpha))
    # Evaluate g_tt in spheroidal coordinates, axial and equatorial rays.
    def gtt(x):
        rho2=(1-K*t*t)*(1-x*x)
        ds=[(rho2+(x-z*t)**2).sqrt() for z in ends]
        U=O
        for i,L in enumerate(lengths):
            d=ds[i]+ds[i+1]
            U=U+((d-L*t)/(d+L*t)).log()/4
        return -(2*U).exp()
    axis,equator=gtt(A(1)),gtt(A(0))
    eq(axis[1],2*M); eq(axis[2],equator[2])
    m2=(axis[3]-equator[3])/3
    frac=[sum((L for L,b in zip(lengths,colors) if b==j),A(0))/total for j in range(k)]
    eq(m2/M**3,a(2,3)*(1-sum(x*x for x in frac)))
    eq(3*m2/M**3+alpha,3)
    if k>1: assert m2>0
    else: eq(m2,A(0))
for m in range(1,10):
    for k in range(1,min(5,m)+1):
        chain([a((i+1)**2+5,23) for i in range(m)],[i%k for i in range(m)])
report('35 touching chains, k=1..5, formal series')
for p in range(9):
    c,M,S=a(7,11),a(3,2),a(2,7)
    D=1-c*c*t*t; E=D+(p*c)**2*t*t
    gamma=(E.log())/2 # equator
    K=-2*gamma[2]
    eq(K,c**2*(1-p*p))
    Q=M*M+S-K
    eq(Q-M*M-S-3*c*c,(p*p-4)*c*c)
    if p>0:
        eq(((p*c)**2/c**2).sqrt(),A(p))
        assert Q>0
    if p>2: assert Q>M*M+S+3*c*c
    if p==2: eq(Q,M*M+S+3*c*c)
    b,s=a(p+2,3),a(p,5)
    eq(((2*s+b)/4)**2+3*b*b/16-3*b*s/4,((b-s)/2)**2)
eq(A(25)**2+1152-1780,A(-3))
report('Flux, base gamma and winding thresholds')
# Rebuild the trial in the polynomial ring from its radial entry alone.
t=Poly([0,1]); f=1-t
def divide(z,b):
    v,w=divmod(z,b)
    for a0 in w.coeffs(): eq(a0,A(0))
    return v
def trial(v,expected):
    b=divide(t**3*divide(f*v,t**2).derivative(),3*t-2)
    e=-v-2*b
    eq(e(A(1)),v(A(1)))
    H=f*(e.derivative()**2+v.derivative()**2+2*b.derivative()**2)+divide((e-v)**2,2*f)+divide(4*f*(v-b)**2,t**2)-divide(4*(e-b)*(v-b),t)
    N=divide(e**2+v**2+2*b**2,t**4)
    h,n=H.integral()(A(1)),N.integral()(A(1))
    eq(h,expected[0]);eq(n,expected[1]);assert h<0 and n>0
    rate=(-h/n).sqrt()/4
    print('H',h.str(26),'N',n.str(26),'bound',rate.str(48))
    return rate
trial(t**4,(-a(4,7),a(4,5)))
assert trial(t**4*(1000+(2-3*t)**2*(-521+793*t-355*t*t)),(-a(10355741012,15015),a(13492256842,15015)))>a(219022,10**6)
R=80*A(132712440000)/a(299792458,1000)**2
assert 118<R<a(1182,10)
print('10 nominal solar masses, R [km]',R.str(24))
report('TT quotient and exact divisions')
print('ALL FINITE BALL TESTS PASS')
