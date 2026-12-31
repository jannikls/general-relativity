"""Additional independent parameter checks and explicit tail bounds."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
from flint import ctx,arb as A,fmpq as Q
import sys
ctx.prec=int(sys.argv[1])
pi=A.pi()
for v in [Q(-99,100),Q(99,100),Q(3,10), Q(499,500)]:
    a=A(v)
    r=1+(1-a*a).sqrt()
    beta=4*pi*r/(r-1)
    w=abs(a/(r*r+a*a))*beta
    lam=(-w).exp()
    assert 0<lam and lam<1 and (w-2*pi*abs(a)/(1-a*a).sqrt()).contains(0)
    print('chi',v,'weight',w.str(26),'lambda',lam.str(28))
# All tails here are positive with monotonically decreasing successive ratios.
for z in [A(1)/10,A(1),A(5)]:
    for name,F,fac in [
        ('theta',lambda k:(-z*k*k/2).exp(),2),
        ('dual',lambda k:(2*pi/z).sqrt()*(-2*pi*pi*k*k/z).exp(),2),
        ('one',lambda k:(2*k+1)*(-z*k*(k+1)/2).exp(),1),
        ('two',lambda k:(2*k+1)**2*(-z*k*(k+1)/2).exp(),1)]:
        N=120
        tail=fac*F(N)/(1-F(N+1)/F(N))
        assert tail>0 and tail<A('1e-250')
        total=F(0)+fac*sum(F(j) for j in range(1,N))+A(0,tail.upper())
        if name=='theta':theta=total
        if name=='dual':assert total.overlaps(theta)
        print(name,z.str(4),total.str(25),'tail <=',tail.upper().str(7))
# Exact root data at one charged, rotating lukewarm point. Replacing the
# physical charge or angular momentum by its metric counterpart breaks the bound.
x=Q(3,10); y=Q(71,100)
a2=(x+y)**2-1; Xi=1+a2
e=1-a2-x*x-y*y; m=(x+y)*e/2
Q2=x*y*(e-x*y)-a2; q2=Q2/Xi**2; J2=a2*m*m/Xi**4; D=(e/(2*Xi))**2
assert Q2>0 and a2>0 and D>0
for r,sgn in ((x,1),(y,-1)):
    assert (r*r+a2)*(1-r*r)+Q2==2*m*r
    assert (2*r*(1-a2-2*r*r)-2*m)*sgn>0
assert D**2-q2*D-J2==0 and D**2-Q2*D-J2<0 and D**2-q2*D-a2*m*m<0
print('lukewarm',x,y,'a2',a2,'m',m,'Qmetric2',Q2,'D',D,'wrong charge residual',D**2-Q2*D-J2)
# 4D static Nariai charged pair with two coincident outer horizons
u=Q(3,10); Q2=u*(1-3*u)
assert (1-2*u)**2/4>Q2
print('Nariai u',u,'Q2',Q2,'D',(1-2*u)**2/4)
print('PASS',ctx.prec)
