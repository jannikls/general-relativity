"""High precision independent check, numerical only. Differentiate in x throughout."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as F
import mpmath as mp
import random,subprocess
mp.mp.dps=75
rng=random.Random(271828)
m=mp.mpf
def points():
    for r in range(4):
        for i in range(12):
            u,v,t=[F(rng.randrange(1,63),64) for j in range(3)]
            if r==0: yield r,(8*u,v,t)
            if r==1: yield r,(u/8,8*v,t)
            if r==2: yield r,(u/8,v,t*4)
            if r==3: yield r,(u/8,v,t)
data=list(points())
payload=''.join(str(r)+' '+ ' '.join(f'{v.numerator} {v.denominator}' for v in x)+'\n' for r,x in data)
p=subprocess.run(['./check','512','1','3'],input=payload,text=True,capture_output=True,check=True)
lines=p.stdout.splitlines()[1:]
assert len(lines)==len(data)
errors=[m(0)]*8
for (r,y),line in zip(data,lines):
    i,j,k=[m(t.numerator)/t.denominator for t in y]
    if r==0:x,D=i,j
    if r==1:x,D=1/i,i*j
    if r==2:x,D,k=1/(i*j),j,i*k
    if r==3:x,D=1/(i*j*k),j
    q=1-D
    fac=[D,x*D,1,1][r]
    scale=x if r==0 else 1
    amp=q*(1-k)
    e=8/(3+mp.sqrt(9+16*q))
    c=mp.findroot(lambda a:k*D*a**3+(1+D+k*D)*a*a-4,(1,2))
    def R(u): return k*D*u*u+2*(1+D)*u+4
    def Z(u): return (u-c)/(u+c)
    def G(u): return amp/(2+D*(u-c)**2/(u+c))
    def f(u): return Z(u)*(1+2*Z(u)/5)*(1+amp/2-G(u))
    def speed(u):return u/mp.sqrt(R(u))
    def ds(fn,u):return speed(u)*mp.diff(fn,u)
    def dss(fn,u):return (u/R(u)-u*u*mp.diff(R,u)/(2*R(u)**2))*mp.diff(fn,u)+u*u/R(u)*mp.diff(fn,u,2)
    def h(u):return f(u)*ds(G,u)
    def N(u):return ((u+2)**2*R(u))**m('.25')
    def Ftilde(u):return (u+2)*R(u)/u
    def V(u):
        p=(2*D**2*u**3+7*D*u*u+u*(3-D)**2-4*D)/((u+2)*(D*u+2)**2)
        return (2-q*e/(D*u+2)+p)/Ftilde(u)+dss(N,u)/N(u)
    mult=R(x)**m('1.5')/scale
    def op(fn):return mult*(-f(x)*ds(fn,x)+h(x)*fn(x))
    base=op(V)-mult*(ds(lambda t:dss(f,t),x)+dss(h,x))/2
    g=op(lambda t:(e-2/(D*t+2))/Ftilde(t))/(Z(x)*fac)
    alpha=op(lambda t:1/Ftilde(t))/Z(x)**2
    gamma=-mult*h(x)*D/(4*amp)/(Z(x)*fac)**2
    if r>=2:gamma*=2*(1+D)*x/R(x)
    want=[base,g,fac,alpha,gamma,(3+q*e)/2,q,Z(x)]
    actual=[m(t.strip('[]').split()[0]) for t in line.strip('|').split('|')]
    assert len(actual)==8
    for j,(a,b) in enumerate(zip(want,actual)):
        err=abs(a-b)/(1+abs(a))
        errors[j]=max(errors[j],err)
        assert err<m('1e-31'), (r,x,D,k,j,a,b)
print('points',len(data),'mpmath',mp.__version__,'decimal digits',mp.mp.dps)
print('max abs error / (1+abs(reference)) by field')
for field,v in zip('base g fac A H n q Z'.split(),errors):print(field,mp.nstr(v,6))
print('PASS')
