"""Arb enclosures of the analytic inputs (python-flint).  1: magnetic horizon weight; 2: radial overlaps; 3: flux constants M_s; 4: final quadrupole ratios."""
from flint import arb,acb,fmpq,fmpz,ctx
from fractions import Fraction as F
import closed as CL
ctx.prec=600
# 1. a_+(l) = lim (1/h) Gamma(C)/(Gamma(A-1)Gamma(B-1)) / F_0(1), evaluated on the ball h in [2^-200(1-2^-60), 2^-200(1+2^-60)]
h=arb(2)**-200*arb(1,arb(2)**-60)
worst=0
for l in range(2,41):
    al=1/(1+h);sg=(l+1)*al;C=2*al-2*sg;A=-sg;B=1+2*al-sg
    f0=arb(1)
    for k in range(l-2): f0*=arb(1-l+k)/arb(-2*l+k)
    v=C.gamma()*(A-1).rgamma()*(B-1).rgamma()/h/f0;t=arb(fmpq(-(l*l-1),2*l));d=abs(v-t)
    assert d.upper()<arb(2)**-50,(l,d);worst=max(worst,float(d.upper()))
print('1. a_+ magnetic = -(l^2-1)/(2l) for l=2..40, distance at most',worst)
# 2. radial overlaps by rigorous quadrature
P=lambda l,x:acb(x).legendre_p(l)
def T(l,x):  # (x^2-1) P_l'' from polynomial
    p=CL.T(l);r=acb(0)
    for c in reversed(p.coeffs()): r=r*x+acb(arb(c))
    return r
def LP(l,x):
    r=acb(0)
    for c in reversed(CL.leg(l).coeffs()): r=r*x+acb(arb(c))
    return r
ctx.prec=200;n=0
for a,b,J in [(2,2,2),(2,3,3),(3,3,2),(3,3,4),(2,4,4),(3,4,5),(4,4,6),(4,6,4)]:
    i1=acb.integral(lambda x,_:LP(J,x)*T(a,x)*T(b,x),-1,1).real;i2=acb.integral(lambda x,_:T(J,x)*T(a,x)*T(b,x),-1,1).real
    assert i1.contains(CL.RT(J,a,b)) and i2.contains(CL.RV(J,a,b));n+=2
print('2.',n,'radial overlaps: Arb quadrature contains the exact rationals (R_T(3,3,2)=R_T(4,6,4)=0)')
# 3. flux constants: Wronskians of growing and decaying tides at w=3 with jets
def jetQ(J,w): # Q_J and derivatives up to 3 from Legendre Q = 1/2 P log((w+1)/(w-1)) - W
    Pn=CL.leg(J);from flint import fmpq_poly
    W=fmpq_poly([0])
    for k in range(1,J+1): W+=CL.leg(k-1)*CL.leg(J-k)/k
    ev=lambda p,x:sum((arb(c)*x**i for i,c in enumerate(p.coeffs())),arb(0))
    L=[((w+1)/(w-1)).log()/2]
    # derivative of 1/2 log((w+1)/(w-1)) = -1/(w^2-1)
    q=w*w-1;L+=[-1/q,2*w/q**2,2/q**2-8*w*w/q**3]
    from math import comb
    D=[Pn]
    for i in range(3): D.append(D[-1].derivative())
    Wd=[W]
    for i in range(3): Wd.append(Wd[-1].derivative())
    return [sum((comb(m,i)*ev(D[i],w)*L[m-i] for i in range(m+1)),arb(0))-ev(Wd[m],w) for m in range(4)],[ev(d,w) for d in D]
w=arb(3);p=w*w-1
for J in range(2,9):
    Q,Pj=jetQ(J,w);LJ=J*(J+1)
    f=lambda q:(p*q[2],2*w*q[2]+p*q[3])                      # T=p q'', T'
    a=lambda q:((w+1)/(w-1)*(p*f(q)[1]+2*f(q)[0])/LJ,(w+1)/(w-1)*f(q)[0]) # a, a'
    e4=((w-1)/(w+1))**2
    flT=-p/2*(Pj[0]*Q[1]-Pj[1]*Q[0]);flV=e4*(a(Pj)[0]*a(Q)[1]-a(Pj)[1]*a(Q)[0])
    phi=lambda q:(f(q)[0],f(q)[1],-4*q[1],-4*q[2])
    x,y=phi(Pj),phi(Q);flS=-4*p*(x[0]*y[1]-x[1]*y[0])-4*(x[0]*y[2]-x[2]*y[0])+p*(x[2]*y[3]-x[3]*y[2])
    # log(w-1) coefficient of the decaying tide is -1/2, so M_s = 2*flux
    for nme,fl,M in (('T',flT,1),('V',flV,2*(LJ-2)),('S',flS,8*LJ*(LJ-2))): assert (2*fl).contains(M) and (2*fl).rad()<1e-40,(nme,J,fl)
print('3. M_T=1, M_V=2(L-2), M_S=8L(L-2) enclosed for J=2..8')
# 4. ratios
for s in ('E20,E22,B2-1,B2-1',):
    sh=CL.shadow(CL.parse(s));cs=fmpq(19456,4725);r=(arb(fmpq(9,8)*cs+sh['T']+sh['V']+sh['S']))/arb(cs);assert r.contains(fmpq(11881,10640));print('4. row ratio',r.str(30),'contains 11881/10640')
