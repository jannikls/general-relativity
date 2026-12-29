"""Kerr Teukolsky equations and Leaver recurrences."""
if not __debug__: raise RuntimeError("Proof requires assertions. Remove -O")
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
vendor=ROOT.parents[1]/'vendor'
sys.path.insert(0,str(vendor))
import flint
assert flint.__version__=='0.9.0' and Path(flint.__file__).resolve().is_relative_to(vendor)
from flint import acb as C, arb as R, acb_series as S, acb_poly as P, ctx
I=C(0,1)
sector=[2]
ctx.prec=128
def box(r):return C(R(0,r),R(0,r))
def span(x,y):
    r=R(x).union(R(y))
    assert r.contains(x) and r.contains(y)
    return r
def radial(w,A,a):
    return radial2(w,A,a)
def angular(w,A,a):
    c=w*a
    return -8-2*sector[0],-6-2*sector[0],5-4*c,4-A-c*c-2*(sector[0]+1)*c,2*c,0
def abc(D,n,ang=False):
    x,y,z,v,r,t=D
    return ((-2 if ang else 1)*n*n+x*n+y,(1 if ang else -2)*n*n+z*n+v,
            (0 if ang else n*n)+r*n+t)

def asym(D,k=9,cd=None):
    # Solve H+B M+U M Mnext=0 order by order. Drop cancelling linear part.
    x,y,z,v,r,t=D
    c=(-cd[4]).sqrt() if cd is not None else (-(x+z+r)).sqrt()
    if cd and not c.real>0:
        u=-cd[4]
        assert u.imag<0
        v=-((abs(u)-u.real)/2).sqrt()
        c=C(u.imag/(2*v),v)
    assert c.real>0
    ctx.cap=k+2
    u=S([0,0,x,0,y])
    Z,V,Y=(cd[2],cd[3],cd[5]) if cd else (z+2*x,v+2*y,t+v+y)
    h=S([0,0,0,0,Y])
    z1=S([0,0,Z,0,V])
    T=S([0,1])
    tp=T*(1+T*T).rsqrt()
    m=S([0,-c,(-Z+R("0.5"))/2])
    for j in range(3,k+1):
        m1=m(tp)
        diff=sum((tp**i-T**i)*m[i] for i in range(1,j)) if j>2 else 0
        q=h+(1+u)*diff+z1*m+(1+u)*m*m1
        m+=S([0]*j+[q[j+1]/(2*c)])
    return [C(1)]+[m[j] for j in range(1,k+1)]

def val(p,x):
    a=p[-1]
    for b in reversed(p[:-1]):a=a*x+b
    return a
def tail(D,N,k=6,detail=False,cd=None):
    x,y,z,v,r,t=D
    m=asym(D,k,cd)
    b=1/R(N+1).sqrt()
    # rationalize T and Tnext by s
    s=P([0,1]); l=1-s*s; f=1+s*s
    def numer(l):
        a=P([m[0]])
        for i in range(1,k+1):a=a*l+(2*s)**i*m[i]
        return a
    U=l**4+4*s**2*l**2*x+16*s**4*y
    B=-2*l**4+4*s**2*l**2*z+16*s**4*v
    H=l**4+4*s**2*l**2*r+16*s**4*t
    E=H*(l*f)**k+(B*f**k+U*numer(f))*numer(l)
    if cd:
        Z,V,p4,Y=cd[2:]
        M=numer(l)-l**k
        M1=numer(f)-f**k
        E=(4*s**2*l**2*p4+16*s**4*Y)*(l*f)**k+(4*s**2*l**2*Z+16*s**4*V)*M*f**k+U*(M1*l**k-M*f**k+M*M1)
    # coefficients through k+1 vanish identically
    err=val([abs(E[j]) for j in range(k+2,E.degree()+1)],b/2)*(b/2)**k/4/(1-b*b/4)**(k+4)
    T=span(R(0),b)
    if k==7:
        gains=[]
        for i in range(24):
            T=span(b*i*i/576,b*(i+1)*(i+1)/576)
            J=1/(1+T*T).sqrt()
            # L= -B-U*Mnext=1+T*L1, UM=1+T*V1
            L1=-T*(z+T*T*v)-J*val(m[1:],T*J)-T*(x+T*T*y)*val(m,T*J)
            V1=val(m[1:],T)+T*(x+T*T*y)*val(m,T)
            Diff=-m[1]*(1+J)-T*(R("0.5")+m[2]*(J*J-1)+T*(val(m[3:],T)+J**3*val(m[3:],T*J))+T*T*(v+2*y)+(x+T*T*y)*T*(val(m[1:],T)+J*val(m[1:],T*J)))
            gain=(2*Diff.real+T*(abs(L1)**2-abs(V1)**2))/(abs(1+T*L1)+abs(1+T*V1))
            gains.append(((gain+abs(1+T*V1)*T*J**2*sum(J**j for j in range(5))/(1+J)).lower()/R((i+1)**2)*576).lower())
        gain=min(gains)
        T=span(R(0),b)
        Uabs=abs(1+T*T*(x+T*T*y))
        e=(2*err/gain).upper()
        if detail:print('weighted',gain.str(5),err.str(5),e.str(5))
        assert gain>0 and e>0 and err<e*(gain-Uabs*e)
        return val(m,b),e*b
    J=1/(1+T*T).sqrt()
    # L= -B-U*Mnext=1+T*L1, UM=1+T*V1
    L1=-T*(z+T*T*v)-J*val(m[1:],T*J)-T*(x+T*T*y)*val(m,T*J)
    V1=val(m[1:],T)+T*(x+T*T*y)*val(m,T)
    Diff=-m[1]*(1+J)-T*(R("0.5")+m[2]*(J*J-1)+T*(val(m[3:],T)+J**3*val(m[3:],T*J))+T*T*(v+2*y)+(x+T*T*y)*T*(val(m[1:],T)+J*val(m[1:],T*J)))
    gain=(2*Diff.real+T*(abs(L1)**2-abs(V1)**2))/(abs(1+T*L1)+abs(1+T*V1))
    e=min((-m[1].real).lower()/4,gain.lower()/4,R('0.07'))
    Uabs=abs(1+T*T*(x+T*T*y))
    if detail:print('N',N,'gain',gain.str(5),'eps',e.str(5),'err',err.str(5))
    assert e>0 and (1+T*L1).real>Uabs*e*b and err<e*(gain-Uabs*e)
    e=min(e, (2*err/(gain.lower()-Uabs*e)).upper())
    assert e>0 and err<e*(gain-Uabs*e)
    return val(m,b),e*b

def cfdata(w,A,a):
    h=(1-a*a).sqrt()
    p=I*w*h
    d=3-2*I*w-2*I*(w-a*sector[0]/2)/h
    Y=4-A-(w*a)**2+2*d*p-4*I*p*w-4*p+4*w*w+10*I*w
    return d+1,d,4*p+4*I*w+6,Y+d*(1+4*I*w)-20*I*w,4*p,Y
def radial2(w,A,a):
    x,y,z,v,r,t=cfdata(w,A,a)
    return x,y,z-2*x,v-2*y,r-z+x,t-v+y
