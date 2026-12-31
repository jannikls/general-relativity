"""Independent spectral and observer enclosures, python-flint 0.9.0. No input tables of finite parts."""
import sys, platform, math, resource, time
from functools import lru_cache
import flint
from flint import arb as A, acb, arb_series as Series, ctx, fmpq as Q
start = time.monotonic()
bits = int(sys.argv[1])
P,T,L,H,m,J = {256:(65,16,54,160,44,45),512:(102,24,80,224,64,70)}[bits]
ctx.prec, ctx.threads, ctx.cap = bits,1,J+1
pi=A.pi()
print('host',platform.system(),platform.machine(),'flint',flint.__version__,flint.__FLINT_VERSION__,flush=True)
print('parameters bits P T L H m J',bits,P,T,L,H,m,J)
def log(x): return A(x).log()
def err(x): return A(0,1)*abs(x).upper()
def check(x,y):
    if not A(x).overlaps(A(y)):
        raise ValueError(("disjoint",x,y))
def emit(tag,x):
    x=A(x)
    if not (x.is_finite() and x.rad()<A(10)**-46):
        raise ValueError((tag,x))
    if x.overlaps(x+A(10)**-42):
        raise ValueError((tag,"displacement"))
    print('BALL',tag,x.str(63 if bits==256 else 100))
def zd(j,a=1): return Series([-j,1],2).zeta(A(a))[1]
def row(u,d,a,b,c):
    # nu = u,u+1,... ; mult = a nu^3+b nu ; lambda = c (nu^2-d^2)
    u,d,a,b,c=map(A,(u,d,a,b,c))
    h0=a*(A(-3).zeta(u)+d**4/4)+b*(A(-1).zeta(u)+d**2/2)
    z=-h0*log(c)-a*d**4*2/3-b*d**2
    for v in [d,-d]:
        z+=a*zd(3,u-v)+3*v*a*zd(2,u-v)+(3*v*v*a+b)*zd(1,u-v)+(a*v*v+b)*v*zd(0,u-v)
    return h0,z
def combine(*terms): return tuple(sum(t) for t in zip(*terms))
s=Q(1,3); c=Q(2,3)
zeta={
'S.g':combine(row(Q(7,2),Q(3,2),5*s,Q(-125,12),s),row(Q(7,2),Q(5,2),-1,Q(9,4),s)),
'S.v':combine(row(Q(5,2),Q(1,2),1,Q(-9,4),s),row(Q(5,2),Q(3,2),-s,Q(1,12),s)),
'S.f':row(2,0,4*s,-4*s,s),
'S.h':row(Q(3,2),Q(1,2),s,Q(-1,12),s),
'C.g':row(2,1,2,-18,c),
'C.v':row(Q(5,2),Q(1,2),2,Q(-9,2),c),
'C.h':row(1,0,1,0,c)}
# Heat expansions kept to all polynomial degrees. Error always a bound times x^d.
t=A(1)/T
class Laurent:
    def __init__(self,a,bound=0,d=P):
        self.a,self.bound,self.d=a,A(bound),d
    def norm(self): return sum(abs(v) for v in self.a.values())
    def __add__(self,r):
        if not isinstance(r,Laurent): r=Laurent({0:A(r)})
        a=self.a.copy()
        for k,v in r.a.items(): a[k]=a.get(k,A(0))+v
        return Laurent(a,self.bound+r.bound,min(self.d,r.d))
    def __mul__(self,r):
        if not isinstance(r,Laurent): r=Laurent({0:A(r)})
        a={}
        for i,u in self.a.items():
            for j,v in r.a.items(): a[i+j]=a.get(i+j,A(0))+u*v
        e=self.bound*(r.norm()+r.bound)+r.bound*self.norm()
        return Laurent(a,e,min(self.d+min(0,min(r.a)),r.d+min(0,min(self.a))))
def shift(b):
    h=A(b)*t
    return Laurent({k:h**k/math.factorial(k) for k in range(P)},abs(h)**P*abs(h).exp()/math.factorial(P))
def heat(half):
    a={-1:1/(2*t)}
    for k in range(P):
        j=2*k+2
        B=A.bernoulli(j)*(2*A(2)**(-j)-1 if half else 1)
        a[k]=-B*(-t)**k/(j*math.factorial(k))
    rem=2*A(2*P).zeta()/(2*pi)**(2*P)*t**(P-1)*(pi*2**(2*P+1)*math.factorial(2*P+1)).sqrt()/4
    return Laurent(a,rem,P-1)
th=heat(True)*2*shift(Q(1,4))
U=th+(-1)
R=U+shift(-2)*(-3)
F=heat(False)
# All omitted lattice points have max(i,j)>L. For the omitted region
# |deg| <=16(2i+1)(2j+1), lambda >= i^2+j^2 and E1(t lambda) <= exp(-t lambda).
tail=32*(A(1)/t+1/(2*t*L))*(-t*L*L).exp()*(1+3*(1/t+pi.sqrt()/t.sqrt()))
@lru_cache(None)
def E(k): return (A(k)*t).expint(1)
def product(key,poly,low,energy,weight,extra=0):
    a0=poly.a[0]
    near=sum(v/k for k,v in poly.a.items() if k)+err(poly.bound/poly.d)
    far=err(tail)
    for i in range(low,L+1):
        for j in range(low,i+1):
            far+=(1 if i==j else 2)*weight(i,j)*E(energy(i,j))
    zeta['N.'+key]=a0,near+far+a0*(log(t)+A.const_euler())+extra
    print('BOUND',key,(poly.bound/poly.d).str(6),tail.str(6))
def lap(i,j): return i*(i+1)+j*(j+1)
def mul(i,j): return (2*i+1)*(2*j+1)
# The net l=n=1 excess ghost and the absolute exchange eigenvalue combine to -17.
product('g',R*R*shift(2)*2+shift(-2)*(-17),2,lambda i,j:lap(i,j)-2,lambda i,j:2*mul(i,j),-17*E(2))
product('v',U*U*2,1,lap,lambda i,j:2*mul(i,j))
product('f',F*F*16,1,lambda i,j:i*i+j*j,lambda i,j:16*i*j)
product('h',th*th*shift(-c),0,lambda i,j:lap(i,j)+c,mul)
# Independently compare local log anomalies, including the zero mode terms.
Z={}; alpha={}
for X,chi,v,K,ck,vol,norm in [
 ('S',2,Q(1),10,5,A(2)/3*(2*pi)**6,3/(10*pi)),
 ('N',4,Q(2,3),6,0,64*pi**4,1/(9*pi)),
 ('C',3,Q(3,4),8,0,256*pi**5*A(3).sqrt()/3,9/(64*pi))]:
    a={'g':(106*chi-783*v)/45,'v':(-13*chi-36*v)/90,
       'f':(7*chi-36*v)/360,'h':(chi-3*v)/90}
    for k in ('gvh' if X=='C' else 'gvfh'):
        key=X+'.'+k
        y,z=zeta[key]
        target={'g':a[k]+2*K+ck-1,'v':a[k]+2,'f':-2*a[k],'h':a[k]}[k]
        check(y,target)
        alpha[key]=a[k]
        val={'g':(z-log(2)+ck*log(c)-K*log(norm))/2-log(vol),
             'v':(z-log(48*pi**3*v))/2,'f':-z/4,'h':z/2}[k]
        Z[key]=val
        emit(key+'.z0',y); emit(key+'.zp',z); emit(key+'.log',val)
        print('EXACT',key,'z0',target,'A',a[k],'p',a[k]/2-(Q(K,2) if k=='g' else 0))
z1,z3=zd(1),zd(3)
check(Z['C.v'],A(11)/30*log(c)+A(13)/48-log(4*pi**Q(3,2))+3*(A(1)/12-z1)+2*z3)
check(Z['S.g'],-log(8*pi/3)+A(715)/48-47*z1/3+2*z3/3-571*log(3)/90)
check(Z['C.g'],A(25)/3-1081*log(2)/120+7*log(3)/2-12*z1+2*z3-359*log(3)/120-4*log(3/(8*pi))-log(A(3).sqrt()*pi**5/3))
I={}
for k in 'gvh':
    I[k]=16*Z['C.'+k]-9*Z['N.'+k]-6*Z['S.'+k]
    emit('I.'+k,I[k])
    if not (16*alpha['C.'+k]-9*alpha['N.'+k]-6*alpha['S.'+k]==0):
        raise ValueError(("anomaly",k))
emit('I.gv',I['g']+I['v'])
# Oriented primitive orbits, with common reversal division by two for a real particle.
sphere=8*pi**3/3*(A(3).sqrt()/(2*pi))**3/2
nariai=4*pi/(2*pi)*4*pi/(4*pi**2)/2
pref=nariai/sphere
emit('line.sphere',sphere); emit('line.product',nariai); emit('line.pref',pref)
emit('line.alternative',2/(3*pi).sqrt())
if pref.overlaps(2/(3*pi).sqrt()):
    raise ValueError("unresolved orbit constants")
for k in 'gvfh': emit('ratio.'+k,(Z['N.'+k]-Z['S.'+k]).exp())
for name,nv,nf,nh in [('G',0,0,0),('GV',1,0,0),('GV1',1,1,0),('GV3',1,3,0),('SM',12,45,4)]:
    def total(X,table): return sum(b*table[X+'.'+k] for k,b in zip('gvfh',[1,nv,nf,nh]))
    for X in 'NS':
        emit(name+'.'+X+'.log',total(X,Z))
        print('EXACT',name,X,'combined p',total(X,alpha)/2-(3 if X=='N' else 5))
    d=total('N',alpha)-total('S',alpha)
    print('EXACT',name,'delta',d,'p',2+d/2)
    q=total('N',Z)-total('S',Z)
    emit(name+'.ratio',q.exp()); emit(name+'.Planck',(q-log(3*pi)*d/2).exp()); emit(name+'.observer',q.exp()*pref)
print('determinants passed',flush=True)
# Observer. Shifted Euler-Maclaurin on log Gamma about i*y, with analytic
# coefficients in x=(n+1/2)^(-2). Avoid any discretized contour for coefficients.
def ring(n):
    if n==0: return A(2)/3
    if n==1: return A(1)/2
    b=A(n*(n+1)-2)
    y=(b-A(1)/4).sqrt()/2
    return b/(b+2)/2*abs(acb(A(1)/4,y).gamma()/acb(A(3)/4,y).gamma())**2
def Bquarter(j):
    return A(sum(math.comb(j,k)*Q.bernoulli(k)*Q(1,4)**(j-k) for k in range(j+1)))
def logcoeff(k): return 4*(-1)**(k//2+1)*Bquarter(k+1)/(k*(k+1))
def tail_ring():
    h=A(H)+A(1)/2
    r=A(1)/1024
    x=Series([0,1])
    y2=4*x/(1-5*x/2)
    boundary=4*r/(1-5*r/2)
    p=Series([0]); sup=A(0)
    for k in range(2,m,2):
        a=logcoeff(k)
        p+=a*y2**(k//2)
        sup+=abs(a)*boundary**(k//2)
    major=2*(1+2*r/(1-r/4))/(1-5*r/2).sqrt()*sup.exp()
    if not (major<3):
        raise ValueError(("majorant",major))
    model=2*(1-2*x/(1-x/4))/(1-5*x/2).sqrt()*p.exp()-2
    check(model[0],0)
    ans=sum(model[k]*A(2*k).zeta(h) for k in range(1,J+1))
    trunc=(major+2)*A(2*J+2).zeta(h)/r**(J+1)/(1-1/(r*h*h))
    # m is even, the four log remainders are bounded before exponentiation
    y0=(h*h-A(5)/2).sqrt()/2
    bnd=4*2*A(m).zeta()*math.factorial(m-1)/(2*pi)**m*pi/2*y0**(1-m)
    stir=major*bnd*bnd.exp()*(1+h/(m-2))
    print('BOUND ring expansion',trunc.str(6),'EM',stir.str(6),'majorant',major.str(6))
    return ans+err(trunc+stir)
# Direct independent partial sum bounds. For l=2k the omitted summand
# <= 2/k^2 for k>2 by Wallis. This checks singular limits as well.
for n in (0,1,2,3,7,23):
    q=A(1); u=A(0); limit=2000
    for i in range(1,limit+1):
        q*=Q(2*i-1,2*i)
        a=2*i*(2*i+1)
        u+=(4*i+1)*q*q*a/((a-2)*(a+n*(n+1)-2))
    if not (u<ring(n)<u+A(2)/limit):
        raise ValueError(("ring tail",n))
    print('RING check',n,(ring(n)-u).str(10))
wn=pi*(sum((2*n+1)*ring(n)-2 for n in range(H))+tail_ring())
ws=-4*pi
# Exceptional l=0,n=1 trace, action coefficient -1/(4G) in A.
extra=-2*pi*pi*3/(4*pi)
check(extra+3*pi*ring(1),0)
for k,x in [('ring',wn),('S4',ws),('backRing',(wn-ws)/2),
            ('dipole',extra),('inclDipole',wn+extra),('backInclDipole',(wn+extra-ws)/2),
            ('smeared',pi*ring(0)),('Boltzmann',2*pi*(A(3).sqrt()-1))]:
    emit('observer.'+k,x)
# Desingularized nonlinear shell and linear slope. z=sqrt(r^2-1), p=1-z*q.
# q^2*(3-z*q)=2*(2*r^2+2*r-1)/(r+1), hence q(0)=1 and q'(0)=1/6.
q0=A(1); dq=q0**3/(6*q0)
slope=2*pi*((-1)-dq+A(1)/2)/2
check(-slope,pi*ring(0))
emit('shell.minusSlope',-slope)
for u in [Q(10001,10000),Q(6,5),Q(149,100)]:
    r=A(u).sqrt(); p=2*((r*(3-2*u)).asin()/3).sin()
    length=4*pi*p*A(u-1).sqrt()/(1-p*p)
    check(length**2,8*pi*pi*p*p*(2+p)/(1+p)**2*(r+1)/(2*u+2*r-1))
    print('SHELL r^2',u,'L',length.str(20))
print('PASS seconds',round(time.monotonic()-start,3),'maxRSS_native',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
