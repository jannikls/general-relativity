"""Use proper distance, principal curvatures and a factored polynomial with prescribed roots."""
import sympy as s
def eq(a,b=0):
    if s.cancel(a-b)!=0: raise ArithmeticError(s.factor(a-b))
t,u,L,x,p,q,A,B,J=s.symbols('t u L x p q A B J',positive=True)
W=1-t*t
h=(A*(1+t*t)+2*B*t)/W
eq(s.diff(W*s.diff(h,t),t),4*h/W)
electric=s.diff(h,t)/(2*L)
magnetic=-h/(L*W)
dc=s.factor((magnetic**2-electric**2)*L**2*W**2)
print('stress invariant',dc)
b0,b1,b2,b3,b4=s.symbols('b0:5')
F=b0+b1*t+b2*t**2+b3*t**3+b4*t**4
f=F/W
# Rescale the metric by 1/L. Intrinsic slice curvature follows from the circle submersion.
def dot(z): return s.sqrt(f)*s.diff(z,t)
kf=dot(f)/(2*f)
kb=dot(W)/(2*W)
RicB=s.cancel(1/W-2*f/W**2-dot(kb)-kb*(kf+2*kb))
RicF=s.cancel(2*f/W**2-dot(kf)-kf*(kf+2*kb))
RicN=s.cancel(-dot(kf)-2*dot(kb)-kf**2-2*kb**2)
eq(RicF,RicN)
system=[RicF-L+x*dc/(L*W**2),RicB-L-x*dc/(L*W**2)]
coefs=[c for g in system for c in s.Poly(s.cancel(g*W**2),t).all_coeffs()]
sol=s.solve(coefs,[b0,b1,b2,b3,b4],dict=True)[0]
print('all coefficients (b1 free)',sol)
for g in system: eq(g.subs(sol))
P=s.factor(F.subs(sol).subs(b1,0))
bolt=2*s.diff(P,t).subs(t,u)+1-u*u
N2=s.factor(s.solve(bolt,L)[0])
C=s.factor(N2*P.subs({L:N2,t:u,x:0}))
print('symmetric L, x*stress',N2,C)
vac=next(i for i,j in s.factor_list(C.as_numer_denom()[0],u)[1] if s.degree(i)==4)
nu=s.nsolve(vac,u,0.28,prec=85)
vol=s.factor(s.integrate(32*L**2*W,(t,-u,u)).subs(L,N2)/24)
print('vacuum nu',nu,'v',vol.subs(u,nu),'e+',(413*vol/30-s.Rational(41,45)).subs(u,nu))
def potential(y,z):
    return s.solve([h.subs(t,y)+p/2,h.subs(t,z)+q/2],(A,B),dict=True)[0]
pot=potential(-u,u)
X=s.factor(C/dc.subs(pot))
print('coupling from bolt data',X)
sf=s.factor((W*h*s.diff(h,t)).subs(t,u).subs(pot)-(W*h*s.diff(h,t)).subs(t,-u).subs(pot))
eq(s.diff(sf,u)*X,3*s.diff(vol,u))
print('action/pi in units alpha',sf)
def variations(P,a=0,b=1):
    y=s.Symbol('y')
    coeff=s.Poly(s.cancel((1+y)**s.degree(P,u)*P.subs(u,(a+b*y)/(1+y))),y).all_coeffs()
    signs=[s.sign(a) for a in coeff if a!=0]
    return sum(a!=b for a,b in zip(signs,signs[1:]))
for m,n in [(1,-1),(1,1),(3,-1),(3,1),(5,1)]:
    subs={p:s.Rational(m,2),q:s.Rational(n,2)}
    z=s.factor(X.subs(subs))
    slope=s.factor(s.diff(z,u))
    up,down=slope.as_numer_denom()
    # Exact subdivision removes the spurious variations in a single full-interval test.
    partition=[s.Rational(i,8) for i in range(9)]
    if any(up.subs(u,a)==0 for a in partition[1:-1]): raise ArithmeticError
    sub=[variations(up,a,b) for a,b in zip(partition,partition[1:])]
    print('derivative variations on whole interval',variations(up),'on eighths',sub)
    zeros=sum(sub)
    eq(zeros,int(m==5))
    print('twice periods',m,n,'limits',s.limit(z,u,0,dir='+'),s.limit(z,u,1,dir='-'),
          'derivative sign variations',zeros,'poles',s.Poly(z.as_numer_denom()[1],u).count_roots(0,1)-int(z.as_numer_denom()[1].subs(u,1)==0)-int(z.as_numer_denom()[1].subs(u,0)==0))
    print('cost',s.N((s.pi*sf.subs(subs)).subs(u,nu),24),'initial slope',s.N((s.pi*s.diff(sf.subs(subs),u)/slope/2).subs(u,nu),24))
    if m==5:
        r=s.Rational
        a,b=r(1,2),r(51,100)
        print('fold derivative endpoints',slope.subs(u,a),slope.subs(u,b))
        if not (slope.subs(u,a)<0<slope.subs(u,b)): raise ArithmeticError
        for pol in z.as_numer_denom(): eq(s.Poly(pol,u).count_roots(a,b),0)
        if z.subs(u,a)<=0: raise ArithmeticError
        root=s.nsolve(up,u,0.502,prec=75)
        print('fold',root,z.subs(u,root))
        test=s.Rational(341,200)
        # Exact two-solution witness above the minimum, both on the same positive branch.
        print('two roots at x=341/200 on (2/5,3/5)')
        eq(s.Poly((z-test).as_numer_denom()[0],u).count_roots(r(2,5),r(3,5)),2)
        eq(s.Poly(z.as_numer_denom()[1],u).count_roots(r(2,5),r(3,5)),0)
# Asymmetric case. Factor out both roots before imposing any endpoint derivatives.
k,D=s.symbols('k D')
y,z=(k-D)/2,(k+D)/2
r=1-2*L+L*(k*k-y*z)/3
other=L*(t*t+k*t)/3+r
poly=(t-y)*(t-z)*other
e1=2*D*other.subs(t,y)+1-y*y
e2=2*D*other.subs(t,z)+1-z*z
print('difference for k nonzero',s.factor(e2-e1))
ls=s.solve(s.cancel((e2-e1)/k),L)[0]
ds=s.solve(e1.subs(L,ls),D)[0]
print('asymmetric L,D',ls,ds)
def reduced(z): return s.factor(z.subs(L,ls).subs(D,ds))
charge=reduced(L*(1-L-poly.subs(t,0)))
pot=potential(y,z)
for sign in [1,-1]:
    ratio=s.factor(charge/reduced(dc.subs(pot).subs({p:s.Rational(1,2),q:s.Rational(sign,2)})))
    print('asymmetric sign',sign,'x',ratio)
    eq(ratio,3*(20-k*k)**2/256 if sign==1 else -3)
# Take product metric with curvatures 1/(1+-h0), and orthogonal 2-form components m/(2 radius^2).
h0,m=s.symbols('h0 m')
U,V=1+h0,1-h0
act=U*V*(-(2/U+2/V-2)+2*x*((m/(2*U))**2+(m/(2*V))**2))
print('product G Lambda I / pi',s.series(act,h0,0,6))
eq(s.diff(act,h0,2).subs(h0,0)/2,2*(x*m*m-1))
