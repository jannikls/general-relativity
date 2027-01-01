"""Independent Arb quadrature, near-boundary HP grid, EH and physical scales."""
import sys
from flint import arb as B, acb as C, ctx, fmpq
from common import finish
bits=int(sys.argv[1])
assert bits in (256,512)
ctx.prec=bits
ctx.threads=1
def fmt(x):return x.str(bits//4)
def kap(u):
    if u==0:return B(2)/5
    return (3+2*u+3*u*u)/(16*u*u*(1+u))-3*(1-u*u)*u.sqrt().atan()/(16*u**2*u.sqrt())
quad=[]
# Eliminate radial integration by homogeneity: t=r+/r, w=t*cos theta.
# For r^-n the residual angular weight is 2 r+^(1-n) (1-w^(n-2))/(n-2).
for params in [(0,10,20,7),(4,9,20,0),(7,12,17,5),(9,8,10,3),(10,13,10,0),(99,108,100,10)]:
    a,r,L,q=[B(x)/10 for x in params]
    H=r*r+a*a
    X=1-(a/L)**2
    m=(H*(1+(r/L)**2)+q*q)/(2*r)
    T=(3*r**4/L**2+(1+(a/L)**2)*r*r-a*a-q*q)/(4*r*H)
    assert T>0
    def integrand(w,analytic):
        z=a*w/r
        D=1+z*z
        u=z*z
        A=1-15*u+15*u*u-u**3
        B5=1-10*u+5*u*u
        B4=1-6*u+u*u
        return 96*(m*m*A*(1-w*w)/(2*r**3)-2*m*q*q*B5*(1-w**3)/(3*r**4)
                  +q**4*B4*(1-w**4)/(4*r**5))/D**5
    def kint(w,analytic):return (1-w**4)/(2*r**5*(1+(a*w/r)**2)**3)
    def fint(w,analytic):return -4*q*q*r*(r*r-(a*w)**2)/(r*r+(a*w)**2)**2
    def test(fun,exact):
        tol=B(2)**(22-bits)
        val=C.integral(fun,0,1,rel_tol=tol,abs_tol=tol)
        assert val.real.overlaps(exact) and 0 in val.imag and val.real.rad()<B(2)**(40-bits)
        return val.real
    K=kap((a/r)**2)/r**5
    W=16*(q*q-2*m*r)*(q*q*r-m*r*r+m*a*a)/H**3+8*q**4*K
    val=test(integrand,W)
    kk=test(kint,K)
    ff=test(fint,-4*q*q*r/H)
    # Test the Euler integral before dividing by Xi, also valid at Xi=0.
    assert (val-8*q**4*kk+16*(m*L*L-r*H)/L**4).overlaps(32*X*T)
    quad.append(dict(tenths=params,W=fmt(val),F=fmt(ff),K=fmt(kk)))
# Test HP by substituting the charge into the original C on a 2D grid.
grid=[B(i)/64 for i in range(64)]+[1-B(2)**(-i) for i in (12,24,32)]
bare_counts=[]
for top,k,c in [(B(199)/45,B(89)/5,B(137)/60),(B(817)/180,B(181)/10,B(283)/120)]:
    neg=0
    for u in grid:
        for f in grid:
            R=1-f*(1-u)
            r=R.sqrt()
            a=(u*R).sqrt()
            H=R*(1+u)
            X=1-u*R
            sq=f*R*(1+u)**2
            m=(H*(1+R)+sq)/(2*r)
            T=(3*R**2+(1+u*R)*R-u*R-sq)/(4*r*H)
            O=a*(1+R)/H
            assert X>0 and T>0 and O<1 and T.overlaps(r*(1-f)/H)
            assert (H**2*(1-R)-sq*(R-u*R)).contains(0)
            measured=top+c*sq**2*kap(u)/(T*X*r**5)
            bare=measured-k*(m-r*H)/(2*T*X)
            compact=top+(-k*(1-R)/2+c*(1-R)**2*(1+u)**3*kap(u)/(R*(1-u)))/(1-O*O)
            assert measured>0 and -measured*X/H<0 and compact.overlaps(bare)
            if f==0:assert measured.overlaps(top) and bare.overlaps(top)
            assert bare>0 or bare<0
            neg+=int(bare<0)
    assert 0<neg<len(grid)**2
    bare_counts.append(neg)
# Small a_EH/Q². Enclose the Maxwell-connected root by exact rational bisection and
# recover the first two Taylor coefficients by two-sided differences.
d=fmpq(1,2**(bits//5))
def eh(e):
    def cubic(t):return t*t*(t-24)+448*e
    l,h=fmpq(23),fmpq(25)
    assert cubic(l)<0<cubic(h)
    for _ in range(bits):
        x=(l+h)/2
        if cubic(x)<0:l=x
        else:h=x
    x=B(B((l+h)/2),B((h-l)/2))
    E=B(e)
    assert 0 in cubic(x)
    return (B(1)/2-6/x+56*E/x**3)/(1-8/x+64*E/x**3)
d1=(eh(d)-eh(-d))/(2*B(d))
d2=(eh(d)+eh(-d)-B(3)/4)/(2*B(d)**2)
assert abs(d1+B(1)/384)<B(d)**2 and abs(d2+B(23)/82944)<B(d)**2
assert not d1.overlaps(-B(302)/10**6) and d2<0
# Physical illustration, nominal CODATA central values. Arithmetic error only.
lp=B('1.616255e-35')
alpha=B('0.0072973525643')
compton=B('3.8615926744e-13')
examples=[]
for inv in [1,10,100]:
    Q=alpha.sqrt()*compton**2*inv/(6*lp)
    S=6*B.pi()*(Q/lp)**2
    grav=(B(137)/60)/(9*B.pi())*(lp/Q)**2*(6*Q/lp).log()
    electron=alpha/(45*B.pi()*inv**2)
    rounding=1/S.sqrt().sqrt()**3
    assert grav<rounding<electron and B('3.9e80')<electron/grav<B('4.4e80')
    examples.append(dict(inverse_field=inv,Q_m=Q.str(10),S=S.str(10),grav=grav.str(10),electron=electron.str(10),
           ratio=(electron/grav).str(10),rounding=rounding.str(10),R_electron=(-3*electron/8).str(10)))
print(examples)
finish('stress'+str(bits),dict(bits=bits,quadrature=quad,HP_points_per_content=len(grid)**2,
    bare_negative=bare_counts,EH_step=str(d),EH_central_linear=fmt(d1),EH_central_quadratic=fmt(d2),
    physical_scales=examples))
