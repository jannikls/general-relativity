"""Noncommutative operator remainder, indicial and contour tests, exact over Q[i]."""
import sympy as S
from sympy.polys.rings import ring
from sympy import QQ_I
from math import comb
assert __debug__
R,r,w,a2,b,Q=ring('r,w,a2,b,Q',QQ_I)
I=R(QQ_I.imag_unit)
D=r*r-2*r+a2; D1=D.diff(r); K=w*(r*r+a2)-b
# P represents sum P_j partial^j / Delta^n. Prepend partial +/- iK/Delta.
def prepend(P,n,sgn=0):
    return [D*p.diff(r)+(sgn*I*K-n*D1)*p+D*q for p,q in zip(P+[R.zero],[R.zero]+P)]
def star(P,n,s,sgn):
    for j in range(2*s):P=prepend(P,n+j,sgn)
    return P,n+s
def rem(P,L):
    # Right pseudo-division by the polynomial radial equation through
    # elimination of the top derivative with (partial^k L).
    while len(P)>2:
        k=len(P)-3
        H=L
        for j in range(k):
            H=[p.diff(r)+q for p,q in zip(H+[R.zero],[R.zero]+H)]
        assert H[-1]==D**2
        P=[p*D**2-P[-1]*h for p,h in zip(P[:-1],H[:-1])]
        while any(P) and all(p%D==0 for p in P):P=[p//D for p in P]
    return P
for s in (0,1,2):
    def pot(i):return K*K-s*i*D1*K+D*(4*i*s*w*r-Q+s*(s-1))
    L=[pot(I),(1-s)*D1*D,D*D]
    P,n=star([R.one],0,s,1)
    dp=prepend(P,n);ddp=prepend(dp,n+1)
    image=[u+(1-s)*D1*v+pot(-I)*z for u,v,z in zip(ddp,dp+[R.zero],P+[R.zero]*2)]
    assert not any(rem(image,L))
    comp,h=star(P,n,s,-1)
    c1=Q**2+4*w*(b-a2*w)
    C=[R.one,c1,c1*((Q-2)**2+36*w*(b-a2*w))+(2*Q-1)*48*w*(2*a2*w-b)+144*w**2*(1-a2)][s]
    comp[0]-=C*D**h
    assert not any(rem(comp,L))
    print('right remainders vanish, image and reversed composition',s,flush=True)
    if s==2:
        comp[0]+=144*w*w*D**h
        assert any(rem(comp,L))
        print('REJECT dropping 144 omega squared from the radial square')
i=S.I
d,k,F,W=S.symbols('D K F w',real=True,nonzero=True)
u=2*k/d
for s in range(3):
    P=S.prod(j+i*u for j in range(1-s,s+1))
    C=1 if s==0 else F
    norm=[-2*i,i*F/2,-i*F/2][s]
    fi=[k,1/k,1/(k*(d*d+4*k*k))][s]
    fo=[k,4*k*(d*d+4*k*k)/(F*d*d),16*k*(d*d+k*k)*(d*d+4*k*k)/(F*d**4)][s]
    assert S.cancel(-d*(s+i*u)*S.conjugate(P)-norm*fo)==0
    assert S.cancel(d**(1-2*s)*(s+i*u)*C/P+norm*fi)==0
    assert S.cancel(-2*i*W*(-2*i*W)**(2*s)/norm-[W,16*W**3/F,64*W**5/F][s])==0
    print('horizon Fi, Fo both signs of D, infinity weight',s)
x,D,w,b,Q,s=S.symbols('x D w b Q s',real=True)
r=1+D/2+x; delta=x*(D+x); K=(2+D)*w-b+(2+D)*w*x+w*x*x
for mu in (-i*((2+D)*w-b)/D,s+i*((2+D)*w-b)/D):
    nu=s-i*((2-D)*w-b)/D
    for phase in [0,i*w]:
        U=mu/x+nu/(D+x)+phase
        a=S.cancel(2*delta*U+(1-s)*delta.diff(x))
        B=S.cancel(delta*(U.diff(x)+U**2)+(1-s)*delta.diff(x)*U+
                   (K**2-i*s*delta.diff(x)*K)/delta+4*i*s*w*r-Q+s*(s-1))
        t=mu+nu
        assert S.cancel(a-D*(2*mu+1-s)-2*(t+1-s)*x-2*phase*delta)==0
        base=t*(t+1-2*s)+4*w*w*(2+D/2)-2*b*w+s*i*w*D-Q+s*(s-1)
        if phase==0: target=base+((4+D)*w*w+2*s*i*w)*x+w*w*x*x
        else:target=base+D*phase*(2*mu+1-s)+x*(2*phase*(t+1)+4*w*w)
        assert S.cancel(B-target)==0
print('both horizon branches, manuscript and alternate radial recurrences')
d,v,E,sig=S.symbols('d v E sigma',positive=True)
a2=1-d*d;r=1+i*d*(v-1/v)/2; b=2*w-d*sig
D=r*r-2*r+a2; K=w*(r*r+a2)-b
Q=E+a2*w*w-2*w*b; z=d*w*v/2
sech=2*v/(v*v+1); th=(v*v-1)/(v*v+1)
for s in (-2,2):
    # Direct Liouville transform of Y, then removal of sqrt(cosh t)
    h=(1-s)*(r-1)/D
    normal=(1-s)*(D-2*(r-1)**2)/D**2+h**2-((K*K-2*i*s*(r-1)*K)/D+4*i*s*w*r-Q+s*(s-1))/D
    P=S.cancel(D*normal+th**2/4-sech**2/2)
    real=(P+S.conjugate(P))/2
    beta=E-S.Rational(31,4)-(15-a2)*w*w/2
    squares=(sig*sech+s*th)**2+(w*d/(2*v)-s)**2+(S.Rational(1,4)+4*w**2)*sech**2
    assert S.cancel(real-beta-z*z-2*s*z-squares)==0
    assert S.cancel(real-beta-z*z+2*s*z-squares)!=0
    print('Liouville three squares',s,'REJECT reversed linear z')
# Solve crossed balance and cross term equations together, using exp(2Y)=1+1/y.
x,y,g,n,U,V,Z=S.symbols('x y g n U V Z')
D=1+1/y
for a,b,R,unmixed,bal1,bal2,goal in [
 (1+n,n,1-g,x*n+(1-g)*(1+x)*(1+n),V-U-1+g*(1+x),D*U-V-g*D*x,g*(n-y)),
 (n,1+n,1-g,x*(1+n)+(1-g)*(1+x)*n,U-V-1+g*(1+x),D*V-U-g*x,g*(n-y)),
 (1+n,n,1+g,(1+x)*n+(1+g)*x*(1+n),U-V-1+g*x,D*V-U-g*(1+x),g*(1+n+y))]:
    sol=S.solve([bal1,bal2,V-unmixed-Z],[U,V,Z],dict=True)[0]
    ev=((1+2*x)*(b+R*a)+g*a+2*Z-1-2*y)/2
    assert S.cancel(ev.subs(sol)-goal)==0
    assert S.cancel((ev-g*a).subs(sol)-goal)!=0
    print('elimination',S.factor(sol[V]),'product',goal,'REJECT negative vacuum term')
print('PASS exact identities')
