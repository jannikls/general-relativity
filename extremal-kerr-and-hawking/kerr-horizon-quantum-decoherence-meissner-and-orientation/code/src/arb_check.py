"""Static Kerr tensor. One FLINT worker. All dimensions in M until SI conversion."""
import math, sys, platform, flint, os
from flint import arb as A, acb as C, ctx
from functools import lru_cache
def require(ok, detail="Arb verification failed"):
    if not ok: raise ValueError(detail)
bits=int(sys.argv[1])
require(bits in (256,512), "unsupported precision")
ctx.prec=bits
ctx.threads=1
pi=A.pi()
I=C(0,1)
fac=math.factorial
def sq(x): return x*x
def show(z):
    require(z.is_finite())
    return z.str(42)
def eq(x,y):
    require(x.is_finite() and A(y).is_finite() and x.overlaps(y), (x,y))
def ball(t):
    require(t>=0)
    return A(0,t.upper())
def g(a,b,m):
    if not m or a==0: return b
    u=pi*a*m
    if b==0: return u
    t=(-2*u/b).exp()
    return u*(1+t)/(1-t)
def modes(a,b):
    # Scaled near-horizon product from the h=+1,+2 static solution.
    # B=2r+, d=2s. Cancel k^2 by hand only in the central channel.
    B=2*(1+b)
    y=g(a,b,1)
    w=g(a,b,2)
    answers=[b**3,y,b**5,y*(1-3*a*a/4),w*(1+3*a*a)]
    for h in (1,2):
        for m in range(0,h+1):
            t=a*m
            p=g(a,b,m)
            for j in range(1,h+1):
                p*=b*b+(t/j)**2
            eq(p,answers[(0 if h==1 else 2)+m])
            if t==0: continue
            k=t/B
            transfer=A(1)/((2*B)**(2*h)*fac(2*h)**2)
            for j in range(1-h,h+1):
                transfer*=4*((j*b)**2+t*t)
            if h==1:
                power=B/(2*pi)*transfer*(4*pi/3)
                norm=1/(3*pi)
            else:
                power=B/(4*pi)*transfer*(16*pi/5)/((b/B)**2+k*k)
                norm=2/(45*pi)
            eq(power/(2*k)*(g(a,b,m)/(pi*t))/norm,p)
            if h==2:
                # independently project Poisson 9.39 onto a unit-norm tide
                tq=(A(2)/45)*a*(8*(1+3*a*a)-3*(4+17*a*a)*(A(1)/2 if m==1 else 0))
                eq(m*power/k,tq)
    return answers
def split(n,e):
    # Hessian of Q:dd(1/r)/2, via STF tensor contraction, not tabulated weights
    Q=[[A(e[i]*e[j])-A(i==j)/3 for j in range(3)] for i in range(3)]
    v=[sum(row[j]*n[j] for j in range(3)) for row in Q]
    f=sum(v[j]*n[j] for j in range(3))
    T=[[(105*n[i]*n[j]*f-15*(int(i==j)*f+2*n[i]*v[j]+2*v[i]*n[j])+6*Q[i][j])/2 for j in range(3)] for i in range(3)]
    N=sum(x*x for row in T for x in row)
    w=[3*T[2][2]**2/2,2*(T[0][2]**2+T[1][2]**2),sq(T[0][0]-T[1][1])/2+2*T[0][1]**2]
    eq(sum(w),N)
    return [t/N for t in w]
def grid():
    X,Y,Z=(1,0,0),(0,1,0),(0,0,1)
    W=[split(n,e) for n,e in [(Z,Z),(Z,X),(X,X),(X,Y),(X,Z),((A(3)/5,0,A(4)/5),(0,A(5)/13,A(12)/13))]]
    for val in ['0','1e-40','0.1','0.5','0.9','0.99','0.9999','0.99999999999999999999','1']:
        a=A(val)
        b=(1-a*a).sqrt()
        h=modes(a,b)
        lab=[sum(x*y for x,y in zip(row,h[2:])) for row in W]
        if val=='1':
            for t,u in zip(lab,[0,A(8)/13,6,A(98)/13,A(50)/13]): eq(t,u*pi)
        print('modes',val,*map(show,h))
        print('splits',val,*map(show,lab))
    # Interval checks supplement the continuum derivation. No gap at chi=0
    # or chi=1 is inferred from sampling.
    for i in range(1,4094):
        a=A(2*i+1)/8192+ball(A(1)/8192)
        b=(1-a*a).sqrt()
        h=modes(a,b)
        require(all(t>0 for t in h))
    for i in range(4094*8,4095*8):
        a=A(2*i+1)/65536+ball(A(1)/65536)
        require(all(t>0 for t in modes(a,(1-a*a).sqrt())))
    print('positive intervals 4101/4101 [1/4096,4095/4096]')

@lru_cache(None)
def angles(l,m,xnum,xden):
    x=A(xnum)/xden
    u=(1-x*x).sqrt()
    # Normalized associated Legendre polynomial at phi=0 and its theta derivative.
    v=A(1)
    dv=A(0)
    for k in range(1,m+1):
        dv,v=-(2*k-1)*(x*v+u*dv),-(2*k-1)*u*v
    prev=dp=A(0)
    for k in range(m+1,l+1):
        new=((2*k-1)*x*v-(k+m-1)*prev)/(k-m)
        dn=((2*k-1)*(x*dv-u*v)-(k+m-1)*dp)/(k-m)
        prev,v,dp,dv=v,new,dv,dn
    norm=((2*l+1)*A(fac(l-m))/(4*pi*fac(l+m))).sqrt()
    return v*norm,dv*norm,(m*v*norm/u if u!=0 else (x*dv*norm if m==1 else A(0)))

def radial(l,m,a,b,r):
    # Coefficients of rho^(-l-1-2j), scaled by rho^(-2j).
    rho=r-1
    z=rho**-2
    D=rho*rho-b*b
    L=l*(l+1)
    p=l+1
    U=R=A(1)
    V=A(0)
    E=A(p)
    q=4*z
    require(q<1)
    N=l+max(24,bits//10)
    for j in range(1,N+1):
        n=p+2*j
        u=z*(b*b*(2*(n-2)**2-L)-(a*m)**2)
        v=z*z*b**4*(n-4)*(n-3)
        V,U=U,(u*U-v*V)/(2*j*(2*l+1+2*j))
        R+=U
        E+=n*U
    # |U_{N+i}| <= H q^i, i>=1 by two-step induction.
    H=abs(U).upper()+q*abs(V).upper()
    R+=ball(H*q/(1-q))
    E+=ball(H*q*(n/(1-q)+2/(1-q)**2))
    return R*rho**(-p),-D*E*rho**(-p-1)
def special_check(l,m,a,b,r,R,F):
    # Different representation, direct 2F1 or Kummer confluent evaluation.
    rho=r-1
    D=rho*rho-b*b
    p=l+1
    if b==0:
        t=2*I*a*m/rho
        y=t.hypgeom_1f1(p,2*p)
        v=t.hypgeom_1f1(p+1,2*p+1)/2
        scale=(-t/2).exp()*rho**(-p)
        der=(t/2-p)*y-t*v
        T=D*scale*der/rho
    else:
        z=rho+b
        t=C(2*b/z)
        h=I*a*m/b
        scale=((1-t).log()*h/2).exp()*z**(-p)
        y=t.hypgeom_2f1(p,p+h,2*p)
        v=t.hypgeom_2f1(p+1,p+1+h,2*p+1)*(p+h)/2
        T=scale*(I*a*m*y-D*(p*y+t*v)/z)
    for s,t in [(scale*y,R),(T,F)]:
        eq(s.real,t)
        require(s.imag.is_finite() and s.imag.contains(0))
def tail(l,a,b,r):
    # l is first omitted. Independently bound *each* m, then sum 2l+1.
    h=r-1-b
    D=(r-1)**2-b*b
    K=r-1+b+2*a
    U=(l+1)*K
    A0=(l*(l+1)+a*a*l*l/D+a*l*(l+1)*K/D)/r+U/r**2
    B0=(l*(l+1)*K/r+a*U/r**2)/r
    C0=l*(l+1)*K/(r*D.sqrt())
    e2=(A0*A0+B0*B0+C0*C0)*(2*l+1)/(4*pi)*h**(-2*l-2)/(l+1)**2
    # 2 lambda/(2l+1)^2 < 1/2, g<=l*(1+pi)
    T=(2*l+1)*(1+pi)*4**l/(2*l)*e2
    q=4/h**2*(A(l+2)/(l+1))**6
    require(q<1)
    return T/(1-q)
def tensors(spin,rval,L,pts):
    r,a=A(rval),A(spin)
    b=(1-a*a).sqrt()
    D=r*r-2*r+a*a
    out=[[A(0) for _ in range(4)] for p in pts]
    for l in range(1,L+1):
        lam=l*(l+1)
        for m in range(l+1):
            R,F=radial(l,m,a,b,r)
            if l in (1,2,5,11) and m in (0,1,l):
                special_check(l,m,a,b,r,R,F)
            weight=A(2*lam)/(2*l+1)**2*g(a,b,m)*(A(fac(l-1))/fac(2*l))**2
            for j in range(1,l+1): weight*=4*((j*b)**2+(a*m)**2)
            if m: weight*=2
            for acc,(num,den) in zip(out,pts):
                x=A(num)/den
                u=(1-x*x).sqrt()
                S=r*r+(a*x)**2
                f=1-2*r/S
                z=C(r,a*x)
                v,d,w=angles(l,m,num,den)
                N=C(F*v,a*R*u*d)
                dr=C((lam-(a*m)**2/D)*R*v,a*F*u*d/D)
                dt=C(F*d,a*R*(m*w-lam*u*v))
                df=C(F*w,a*R*m*d)
                P=-1/(z*(l+1))
                er=P*(dr-N/z)*(D/S).sqrt()
                et=P*(dt+I*a*u*N/z)/S.sqrt()
                ef=P*I*df*(f/D).sqrt()
                for j,t in enumerate((er,et,ef)):
                    acc[j]+=weight*(sq(t.real)+sq(t.imag))
                acc[3]+=weight*(er*et.conjugate()).real
    T=tail(L+1,a,b,r)
    print('tail',rval,spin,L,show(T))
    for acc in out:
        for i in range(len(acc)): acc[i]+=ball(T)
    return out
def axial_gw(a,r):
    b=(1-a*a).sqrt()
    p=1+b
    if b==0:return A(0)
    num=a**6+a**4*(-5*r*r+18*r*p-14*p*p)+a*a*p*(6*r**3-26*r*r*p+18*r*p*p+p**3)+r*r*p**3*(6*r-5*p)
    bracket=6*(p*p+a*a)/(p*p-a*a)*(p*(r-p)/(r*p-a*a)).log()+num/((r-p)*(a*a-r*p))**2
    flux=(p*p+a*a)*(r-p)*(r*p-a*a)/(6*pi*(r*r+a*a)**3*p)*bracket
    return flux*b/(4*p)
def finite():
    for r,L,spins in [(6,48,['0','1']),(10,32,['0','0.5','0.9','0.99','0.9999','1']),(100,15,['0','1']),(1000,10,['0','1']),(100000,7,['0','1'])]:
        if bits==512: L+=6
        pts=[(1,1),(0,1),(3,5)]
        for spin in spins:
            pole,eqtr,mid=tensors(spin,r,L,pts)
            eq(pole[0],axial_gw(A(spin),A(r)))
            eq(pole[1],pole[2])
            eq(pole[3],A(0))
            eq(eqtr[3],A(0))
            diag=[pole[0],pole[1],eqtr[0],eqtr[2],eqtr[1]]
            if spin=='0':
                base=diag
                eq(base[0],base[2])
                eq(base[1],base[4])
                eq(base[1],base[3])
            print("mid",r,spin,*map(show,mid))
            print('absolute',r,spin,*map(show,diag))
            ratios=[p/q for p,q in zip(diag,base)]
            print('ratios',r,spin,*map(show,ratios))
            if spin=="1": require(diag[0].contains(0) and abs(diag[0])<A("1e-30"))
            require(all(t>0 and t.rel_accuracy_bits()>=52 for t in (diag[1:] if spin=="1" else diag)))
            if spin=='1':
                # Minimize over proper meridional direction. Generalized
                # eigenvalue against Schwarzschild. phi decouples by m parity.
                ar,at,af,cross=mid
                tr=ar/base[0]+at/base[1]
                det=(ar*at-cross**2)/(base[0]*base[1])
                lo=2*det/(tr+(tr*tr-4*det).sqrt())
                require(lo>0 and af/base[1]>lo)
                print('floor',r,show(r*r*ratios[-1]/pi),show(r*r*lo/pi))
                if r==100000:
                    require(abs(r*r*ratios[-1]/pi-A(12)/5)<A('0.0001'))
                    x=A(3)/5
                    expect=(12*(1-x*x)*(1-x*x/2)**2+6*((1-x*x)*x/2)**2)/5
                    require(abs(r*r*lo/pi-expect)<A('0.0001'))
            if r==10:
                for mass in (10,4000000,6500000000):
                    c=A(299792458)
                    M=A('1.3271244e20')*mass/c**2
                    conv=A('0.0072973525643')*c/M**3
                    print('SI',mass,spin,*[show(t*conv) for t in diag])
print('host',os.getenv("RUN_ID") or platform.node(),platform.system(),platform.machine(),platform.python_version(),flint.__version__,flint.__FLINT_VERSION__,bits,ctx.threads,flush=True)
grid()
finite()
print('PASS',bits)
