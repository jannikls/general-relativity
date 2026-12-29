"""Independent validation of compact spin cells on Modal using python-flint only."""
if not __debug__: raise SystemExit("Unoptimized Python required")
from flint import arb as A,ctx
ctx.prec=220
N=3000
def hypot(u,v):return (u*u+v*v).sqrt()
z=A(1)/N
t=1+196*z
f=(t*(t+385*z)+637*z*z)/2+(192*t*z+576*z*z)/4
b=f/(1-2*z)
q=(f+z*((2*t+385*z)/2+48*z+(2*t+193*z)*b))/(1-2*z)
if not (q<A(3)/4 and (1+2*z)**5*3/4<A(4)/5): raise ValueError("majorant check")
def norm(E,lo,hi,m):
    w=m/(2*lo); u=m/(2*hi); gap=2*(1-lo*lo)/(1+lo*lo)
    R=1+gap/2 if E else 2*hi*hi/(1+hi*hi)
    rho=hypot(2,4*w) if E else A(0)
    vr=hypot(60,6*w*R)
    b1=hypot(2,4*w*R)
    a,l,aa,ll=map(A,[1,0,0,0])
    tot=[A(0) for _ in range(6)]
    def include(j,term):
        if E:term=term/4
        for k in range(6):
            tot[k]+=term
            term*=2*(j+rho+k+1)
    include(0,A(1))
    for n in range(1,N):
        if E:
            F=hypot(n+1,4*w)*hypot(n-2,2*w*gap)+vr
            G=2*w*gap*hypot(n-3,4*w)
            den=n*hypot(n+2,4*u)
            an=(F*a/2+G*aa/4)/den
            ln=A(0)
        else:
            F=(n-1)*hypot(n-4,4*w*R)+vr
            G=2*w*gap*abs(n-5)
            raw=F*a/2+G*aa/4+hypot(2*n-5,4*w*R)*l/2+2*w*gap*ll/4
            if n==2:an,ln=A(0),raw/2
            else:
                den=n*abs(n-2)
                ln=(F*l/2+G*ll/4)/den
                an=(raw+abs(2*n-2)*ln)/den
        a,l,aa,ll=an,ln,a,l
        include(n,a+l)
    include(N+1,20*(a+l+aa+ll))
    return tot
for i in range(1,32):
    for m in range(1,4):
        lo=A(i)/32;hi=A(i+1)/32
        u=m/(2*hi);w=m/(2*lo)
        E,Z=[norm(k,lo,hi,m) for k in [True,False]]
        def J(a,b):return (a[0]*(b[5]+16*w*b[4])+a[1]*b[4])/4
        den=J(E,Z)+J(Z,E)+J(Z,Z)
        res=4*u*(4+16*u*u)*(1+16*u*u)/den
        if not (res<1): raise ValueError("majorant check")
        pos=res*12*u/(4*w*hypot(2,4*w)*(1+16*w*w))
        def down(x):
            if not (x>0 and x.rad()<x*A('1e-40')): raise ValueError("majorant check")
            return (x*A('0.99999999999999999999')).mid().str(28,radius=False)
        print(i,m,down(res),down(pos))
