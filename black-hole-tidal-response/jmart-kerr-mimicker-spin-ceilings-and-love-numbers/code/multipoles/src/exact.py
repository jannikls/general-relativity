"""Independent rational series, exact metric, ACMC and rod checks. """
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as Q
from math import comb,prod
import csv,sympy as s
from flint import fmpq_mpoly_ctx

def series(l,u):
    # Polynomial in x-1 multiplying the regular power. Equation after conjugating
    # by ((x-1)/(x+1))^(u/2): (x²-1)P'' + 2(x+u)P' - l(l+1)P=0.
    h=[Q(1)]
    for i in range(l):
        h.append(h[-1]*(l-i)*(l+i+1)/(2*(i+1)*(i+1+u)))
    P=[sum(h[j]*comb(j,i)*(-1)**(j-i) for j in range(i,l+1))/h[l] for i in range(l+1)]+[Q(0)]*2
    for i in range(l+1):
        assert (i*(i+1)-l*(l+1))*P[i]+2*u*(i+1)*P[i+1]-(i+2)*(i+1)*P[i+2]==0
    # z=1/x, expand both binomials directly, with no gamma or response recurrence.
    n=2*l+1
    def binom(a):
        b=[Q(1)]
        for i in range(n):b.append(b[-1]*(a-i)/(i+1))
        return b
    left=binom(Q(u,2));right=binom(Q(-u,2))
    t=[sum((-1)**i*left[i]*right[j-i] for i in range(j+1)) for j in range(n+1)]
    a=[sum(P[l-i]*t[j-i] for i in range(min(l,j)+1)) for j in range(n+1)]
    assert a[0]==1 and all(v==0 for v in a[1:n:2])
    return a[-1]
def love():
    with open("pairs.csv","w") as out:
        w=csv.writer(out,lineterminator="\n");w.writerow(["ell","mu","tail_c1","product_c1"])
        for l in range(13):
            for u in range(33):
                k=Q((-1)**(l+1)*u*prod(u*u-i*i for i in range(1,l+1)),
                    prod(range(1,2*l+2,2))*prod(range(1,2*l,2)))
                t=series(l,u);assert t==k and (t==0)==(u<=l)
                w.writerow([l,u,t,k])
    assert series(2,4)==-16
    print("429/429 rational Frobenius + Laurent coefficients, parity, zeros and product agree")

def grs():
    x,y,p,q,H,u,v=fmpq_mpoly_ctx.get(("x","y","p","q","H","u","v")).gens()
    n2=1+H; d=q*(p-H)-H*(p+1)
    def zero(a):
        assert a%d==0,a%d
    zero(H*(p*p+H)*(q*q+H)-n2*(p*q-H)**2)
    zero(q*q*(p*p+H)*n2-H*(q*q+H)*(1+p)**2)
    D=x*(x+2)+n2*(1-y*y)
    P=2*p*(x+n2*(1+y));B=2*q*(x+n2*(1-y))
    G=D+2*(p-q)*x+4*(p-H)-2*n2*(p+q)*(1-y)
    zero((p+q)*((D+P)*D-(D+B)*G)-4*q*(q*q+H)*(x+(1+p)*(1-y))**2)
    zero(D+P-G-(2*q*x+4*H*(p+1)+2*n2*q*(1-y)))
    C=(1+u)*(1+v); X=q*(1+u+v);J2=n2*H*p*q*C
    I=(D+P)*(D+B)*C-(D+P)*D*(u+v+2*u*v)+D*G*u*v
    L=2*n2*(p+X)+4*n2*p*q*C-4*H*(p+1)*u*v
    U=2*(p+X)*x+2*n2*(p-X)*y+L
    w=4*H*p*q*C
    zero(I-D*(D+U)+w*x*x)
    zero((x+2)*I-4*J2*x*(1-y*y)-D*((x+2)*(D+U)-w*x))
    zero(L-w-2*n2*(p+X)-4*q*(p*(1+u+v)+H*u*v))
    zero(n2*(p-X)**2-(p+X)**2+4*p*q*C-H*(p-X)**2-4*p*q*u*v)
    print("GRS all H=n²-1: smoothness, C², G cancellation, warps, affine reduction, global time surplus, kappa floor OK")
    for n in range(2,10):
        for j in range(1,21):
            p0=n*n-1+Q(j,3);q0=Q((n*n-1)*(p0+1),p0-n*n+1)
            u0=Q(j+1,3);v0=Q(2*j,3)
            X0=q0*(1+u0+v0); C0=(1+u0)*(1+v0)
            M=(p0+X0)/2;D0=n*n*(p0-X0)/2;V=n*n*(n*n-1)*p0*q0*C0
            k=(D0**2-n*n*M*M)/V
            assert k>Q(-1,n*n-1) and 4*D0**2/V-4*k==4*n*n*M*M/V
            if k>0:assert k/(n*n-1)<n*n*M*M/V
    print("160 rational members OK")
    for p0,q0,u0,v0 in [(5,9,Q(2,3),Q(10,3)),(27,Q(7,2),Q(2,7),63),(15,4,Q(21,4),95)]:
        assert q0*(p0-3)==3*(p0+1)
        X0=q0*(1+u0+v0);M=(p0+X0)/2;dip=2*(p0-X0);j2=12*p0*q0*(1+u0)*(1+v0)
        q2=4*M-dip*dip/M;assert -q2*M==j2
        print("unit",p0,q0,u0,v0,"M J² M1 M2 S2/J S3/J",M,j2,dip,q2,-2*dip/M,4+3*dip*dip/M**2)

def acmc():
    # Order 3 in u=1/R. Inverse flat spheroidal coordinate transform to required order.
    z,t,A,c,B,Y,L,w,j=s.symbols("z t A c B Y L w j")
    def jet(p):return s.Poly(s.expand(p),z).rem(s.Poly(z**4,z)).as_expr()
    r=1+A*(1-t*t)*z**2/2; y=t*(2-r);x=r-c*z
    D=jet(r*r+z*z*(A*(1-y*y)-c*c))
    inv=jet(2-D)
    ratio=jet(2-r*r+A*z*z)
    e=jet((B*x*z+(L+Y*y)*z*z)*inv-w*jet(x*x*inv**2)*z*z)
    F=jet(1-e/2+3*jet(e**2)/8-5*jet(e**3)/16)
    g=jet(-2*j*z*jet(x*ratio*inv)*F)
    for p,values in [(-F,[B/2,Y/2,3*A*B/4]),(g,[-2*j,0,-5*A*j])]:
        for i,a in enumerate(values):
            pol=s.Poly(p.coeff(z,i+1),t)
            assert pol.degree()<=i and s.expand(pol.nth(i)-a)==0
    print("AC metric jets: M=B/4, M1=Y/4, M2raw=A*M, S1=j, S2raw=0, S3raw=A*j")
    m,d=s.symbols("m d",real=True);I=s.I
    for i,expected in [(2,-A**2*m-A**2*d**2/m),(3,j*(-A**2+3*A**2*d*d/m**2))]:
        Z=d-I*m;bar=d+I*m
        val=(-I/2*(-A/m)**i*Z*bar*(Z**(i-1)-bar**(i-1)) if i==2 else I*j/(2*m)*(-A/m)**(i-1)*(Z**i-bar**i))
        assert s.cancel(val-expected)==0
    assert s.cancel(I*j/(2*m)*(-A/m)*((d-I*m)**2-(d+I*m)**2)+2*j*A*d/m)==0
    print("Bena-Mayerson complex STU sequence l=2,3 OK")
def lattice():
    l,c,z=s.symbols("l c z")
    for p in (2,3):
        m=2*l-p+(p*p-1)*c
        for sign in (-1,1):
            R=s.resultant(m*m+(p*p-1)*c*c-1,(2*(2*l-p)-4*sign)*(1-p*p*c*c)-p*p*c,c)
            assert s.polys.polytools.ground_roots(R,l)=={}
            print("old base",p,sign,s.factor(R),"no rational ell/NK")
    # HPS q=1/2: eliminate n², then z to test rationality of the label.
    q=s.Rational(1,4);b=1+z;s0=1-z;a=b;n2=b*b-z
    P=(1-q**3*z)**2; m=1-q**3*z*z; W=(1+q**3*z)**2-4*q**3*a*a; E=-3*b*b
    f=1-q*q*z*z;g=1-q**4*z*z;d=(1-q)*P*m
    B=s0*f*P+4*q**2*n2*(-2*(1-q)*z*(1-q**3*z)-s0*g)
    Fx=q*B/d; Zx=(1+q)*W*s0/((1-q)*P)
    nY=q*(-B*a*s0+E*a*(f*P-4*q*q*n2*g))/(2*d)+(1+q)*W*a*(E-s0*s0)/(2*(1-q)*P)
    w=q**3*E**2*W/((1-q)**3*P*m)
    eq=s.cancel(nY**2-n2*a*a*((Fx+Zx)**2+4*w)).as_numer_denom()[0]
    print("continuous HPS root equation",s.factor(eq))
    for poly,_ in s.factor_list(eq,z)[1]:
        if not s.Poly(poly,z).count_roots(8,15):continue
        L=4*(1-l)**2*(1-q**3)**2*n2-(1+2*z+(2+z)*q**3)**2
        out=s.resultant(poly,L,z)
        print("label resultant degree",s.degree(out,l),"rational roots",s.polys.polytools.ground_roots(out,l))
        assert not s.polys.polytools.ground_roots(out,l)
    z=2+s.I*s.sqrt(s.Rational(13,3));r=s.expand((z-1)**3/(-6*z*z-2)).simplify().expand()
    assert s.simplify(-s.re(r)*(1-s.re(r))/s.im(r)**2)==-s.Rational(221,243)
    print("limiting phase test -221/243")
if __name__=="__main__":
    love();grs();acmc();lattice()
