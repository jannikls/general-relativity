"""Use formal local power series in x-x0, starting from the divergence gauge.
Pencil moments are evaluated from the first order matrix. No target imports."""
from flint import arb as A, arb_series as S, ctx
from fractions import Fraction
import sys,json
ctx.prec=int(sys.argv[1])
ctx.cap=8
ctx.threads=1
print(ctx)
def require(cond,tag):
    if not cond: raise ArithmeticError(tag)
def radial(x0,D,k):
    global x,Y,T,R,z,b,c0,cR,root,ds,dt,e,q,a
    x=S([x0,1])
    q=1-D
    a=(D-k).sqrt()
    e=8/(3+(9+16*q).sqrt())
    Y=x+2
    T=D*x+2
    R=4+x*(2*(D+1)+k*x)
    root=R.sqrt()
    z=x/Y
    b=e-2/T
    dt=lambda F:x*F.derivative()
    ds=lambda F:dt(F)/root
    # From J = sqrt((x+2/D) y^3) in the spin-plus equation, including
    # the leftover spin-linear contribution before cancellation.
    j=(D/T+3/Y)/2
    p=3/T-(x*Y*j).derivative()+x*Y*j*j
    scale=Y.sqrt()*root.sqrt()
    cR=2-q*e/T+p+R*ds(ds(scale))/(scale*z)
    c0=2-q*e/T+p+dt(dt(Y.sqrt()))/(z*Y.sqrt())
def angular():
    U=2*z-1
    w=1-2/T
    f=U*(1+w/32)
    B=-U*U*w/(32*T)+8*z/(Y*Y)
    return f,B
def potential(theta,N,m,W):
    return (z*(cR+theta+b*N)+2*a*m*W*x)/R
def virial(f,g,E): return f*ds(E)+(ds(f)-g)*E-ds(ds(g))/2
cases,data=json.load(open('io.json'))
require(len(cases)==160 and len(data)==1280 and sum(bool(c[3]) for c in cases)==37,'dimensions')
errors=[0]*8
interior=0
omitted=[]
for i,(u,v,t,out) in enumerate(cases):
    D=A(v)/65536
    radial(A(u)/65536,D,D*t/65536)
    f,B=angular()
    # Pure p=1 uses a local factor proportional to R/x. The normalized linear
    # responses can be read from differences of the virial at unit probes.
    tau=R/x if out else S([1])
    g=tau*(dt(f)+B)/root
    scale=(R*root/(z*tau))[0]
    def probe(L,N):
        return virial(f*tau,g,-potential(L,N,0,0))[0]*scale
    base=probe(0,0)
    vals=[c0[0],dt(c0)[0],cR[0],dt(cR)[0],(g*root/(tau*z))[0],probe(1,0)-base,probe(0,1)-base,base]
    for j,value in enumerate(vals):
        error=abs(value-A(data[8*i+j]))/(1+abs(value))
        require(error < A('1e-49'),(i,j,value,error))
        errors[j]=max(errors[j],float(error.upper()))
    # Exercise cancellation for a continuously varying p, including both limits.
    W=A(i+1)/7
    m=-13
    N=A(-2)
    L=(128*(1+W))**2
    eta=R/x
    outer=u*u*v*t >= 4*65536**4
    tau=eta/(W*eta-2*m*a) if outer else S([1])
    F=tau*f
    G=tau*(dt(f)+B)/root
    E=W**2-potential(L,N,m,W)
    I=virial(F,G,E)
    require((ds(F)+G-3*tau*z*(1-z)/root)[0]>0,'kinetic')
    require((R*root*I/(tau*z)-L/16)[0]>0,("potential",i,u,v,t,out,outer))
    if outer:
        plain=virial(f,(dt(f)+B)/root,E)
        if (R*root*plain/z-L/16)[0]<0: omitted.append(i)
        interior+=int(a>0)
        require(0 in dt(tau*(W-2*m*a*x/R))[0],'Coulomb derivative')
require(omitted,'control should fail somewhere')
print('Synthetic coefficient probes below target when the outer factor is removed:',omitted)
print('PASS 160 tuples, 37 outer, interior p samples',interior,'8 column error bounds',errors)
# Isolate the old center by an exact rational bisection independent of Newton.
D=A(255)/256
k=A(1)/2**50
radial(2**16,D,k)
l,r=Fraction(1),Fraction(2)
for _ in range(ctx.prec-8):
    u=(l+r)/2
    test=(u+1)*u*u+(511<<42)*u*u-(4<<50)
    if test<0:l=u
    else:r=u
r0=A(A(l.numerator)/l.denominator,A(1)/2**(ctx.prec-8))
require(0 in k*r0**3+(1+D+k)*r0**2-4,'root interval')
d=(x-r0)/(x+r0)
strength=q*a*a/(2*D)
C=strength/(2+D*d*(x-r0))
f=d*(5+d)*(1+strength/2-C)/5
H=f*dt(C)+36*a*a*r0*x/(5*(x+2*r0)*(x+8*r0))
g=ds(f)+H/root
def mean(n):
    def integ(m):return (1+(-1)**m)*A(1)/(m+1)
    return 3*(integ(n)-2*integ(n+1)+integ(n+2))/8
require(mean(1).contains(A(-1)/2) and (5*mean(2)).contains(2),'moments')
def trial(W):
    w=a*W
    c=(3+q*e)/2
    h=2*q*w/D
    N=-c-h*mean(1)
    N2=c*c+2*c*h*mean(1)+h*h*mean(2)+q*((1+q)*w/D)**2*(1-mean(2))
    theta=(N2-c*c)/q+2*h-4*q*(w/D)**2
    return (R*root*virial(f,g,W*W-potential(theta,N,1,W)))[0]
c=trial(A(0))
linear=(trial(A(1))-trial(A(-1)))/2
a2=trial(A(1))-linear-c
zero=(-linear-(linear*linear-4*a2*c).sqrt())/(2*a2)
bulk=trial(A(499)/1000)
horizon=a/(1+D+2*k.sqrt())
for name,val in zip(('center','constant','linear','quadratic','root','bulk','horizon'),(r0,c,linear,a2,zero,bulk,horizon)):print(name,val.str(45))
require(c>0 and a2<0 and A('0.49245103939055070')<zero<A('0.492451039390551'),'ceiling')
require(bulk<A('-0.16498630199595') and horizon>A('0.499'),'negative inside')
print('PASS separate trial enclosure')
