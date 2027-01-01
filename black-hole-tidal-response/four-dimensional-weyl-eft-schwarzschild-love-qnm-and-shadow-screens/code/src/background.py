"""Direct spherical Euler derivatives, horizon, null orbit and fixed-J Kerr action."""
import verified
import sympy as s
r,u=s.symbols('r u',positive=True)
f,N=map(lambda z:s.Function(z)(r),('f','N'))
def diff(v,k=1):return s.diff(v,r,k)
# orthonormal covariant 0101,0202,1212,2323
a=diff(f,2)/2+3*diff(f)*diff(N)/(2*N)+f*diff(N,2)/N
b=diff(f)/(2*r)+f*diff(N)/(N*r)
c=-diff(f)/(2*r)
d=(1-f)/r**2
W=(-a+b-c+d)/6
K=4*(a*a+2*b*b+2*c*c+d*d)
J=8*(-a**3-2*b**3+2*c**3+d**3)
F=1-2/r
def euler(L,z):
    return sum((-1)**i*diff(s.diff(L,diff(z,i)),i) for i in range(3))
EH=N*r**2*2*(-a-2*b+2*c+d)
assert s.simplify(euler(EH,N)-2*(1-f-r*diff(f)))==0
assert s.simplify(euler(EH,f)-2*r*diff(N))==0
def at(Y):return s.factor(Y.subs({N:1,f:F}).doit())
def primitive(Y):
    y=s.integrate(s.expand(Y),r)
    assert s.limit(y,r,s.oo)==0 and not y.has(s.Integral)
    return y
def bg(L,p,weyl):
    q=N*r**2*L
    df=primitive(at(euler(q,N))/2)/r
    dn=primitive(-at(euler(q,f))/(2*r))
    A=s.factor(df+2*dn*F)
    rh=-2*df.subs(r,2)
    temp=(dn+2*diff(df)+2*rh*diff(F,2)).subs(r,2)
    # Wald: relative area correction rh, direct curvature term -1/2 dL/da
    alpha=s.Symbol('alpha')
    if weyl:X=96*((-alpha+b-c+d)/6)**3 if p==4 else 48**2*((-alpha+b-c+d)/6)**4
    else:X=8*(-alpha**3-2*b**3+2*c**3+d**3) if p==4 else 16*(alpha**2+2*b*b+2*c*c+d*d)**2
    entropy=rh-at(s.diff(X,alpha).subs(alpha,a)).subs(r,2)/2
    assert (2-p)*entropy==-2*temp
    ph=s.Rational(3,2)*(r*diff(A)-2*A).subs(r,3)
    shadow=-s.Rational(3,2)*A.subs(r,3)
    print('Weyl' if weyl else 'Riemann',p,'df',df,'dn',dn,'dA',A,'rh',rh,'T',temp,'S',entropy,'rph',ph,'bfrac',shadow)
    return A,rh,temp,entropy,ph,shadow
for i,(L,Q,p) in enumerate([(J,96*W**3,4),(K*K,48**2*W**4,6)]):
    h=bg(L,p,False);g=bg(Q,p,True)
    assert h[2:4]==g[2:4] and h[5]==g[5]
    assert g[4]-h[4]==(s.Rational(12,3**5) if i==0 else 0)
    assert s.simplify(g[0]-h[0]-(24*F/r**6-12*diff(F)/r**5 if i==0 else 0))==0
# Kerr at unit mass and a=1. Integral of the perturbing density per unit
# Euclidean time in the extremal limit, using mu/r as integration variable.
z=1+s.I*u
for p,A,target in [(9,96*s.re(z**-9),s.Rational(1,14)),(12,(48*s.re(z**-6))**2,-s.Rational(76,5)),
                    (12,(48*s.im(z**-6))**2,-s.Rational(74,5))]:
    integrand=s.cancel(-A*(1+u**2)*(1-u**(p-4))/(4*(p-4)))
    H=s.integrate(integrand,u,risch=True)
    assert s.cancel(s.diff(H,u)-integrand)==0 and not H.has(s.Integral)
    m=s.simplify(H.subs(u,1)-H.subs(u,0))
    assert m==target
    print('extremal dM at fixed J',m,'dchi at fixed M',-2*m)

