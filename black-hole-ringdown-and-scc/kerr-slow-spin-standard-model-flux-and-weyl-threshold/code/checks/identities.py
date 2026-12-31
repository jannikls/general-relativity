"""Exact checks for all polynomial parameters, without sampled alpha values."""
import sympy as S
u,a,b,p,t,y,e,z=S.symbols("u alpha beta p t y e z",real=True)
V=u**2-a
i=S.I
for j in (1,2,4):
    s=S.Rational(j,2)
    H=lambda f:S.expand(-S.diff(f,u,2)+(V**2+2*j*u)*f)
    for n in range(2*j+1):
        f=g=u**n
        hs=[f]
        for sign in (-1,1):
            for _ in range(j):g=S.expand(V*g+sign*S.diff(g,u))
        for _ in range(j):hs.append(H(hs[-1]))
        rhs=hs[j]
        if j==2:rhs-=4*a*f
        if j==4:rhs+=-40*a*hs[2]+96*hs[1]+144*a*a*f
        if not (S.expand(g-rhs)==0): raise ValueError('identities check failed at original line 18')
    def L(f,s):
        return S.expand(z*S.diff(f,z,2)+(1-s+i*(t+p*z+z*z))*S.diff(f,z)+(b-i*(2*s-1)*(z+p/2))*f)
    for n in range(j+3):
        if not (S.expand(S.diff(L(z**n,s),z,j)-L(S.diff(z**n,z,j),-s))==0): raise ValueError('identities check failed at original line 22')
    det=S.factor(S.Matrix(j,j,lambda n,k:L(z**k,s).coeff(z,n)).det())
    target={1:b,2:b*b+p*p/4-t,4:(b*b+p*p/4-t)*(b*b+9*p*p/4-9*t)+12*b*p+9}[j]
    if not (S.expand(det-target)==0): raise ValueError('identities check failed at original line 25')
    c,h=1,0
    for k in range(1,j+1):
        c,h=S.expand(((b+i*p*(s+S.Rational(1,2)-k))*c+(j+1-k)*(s+1-k+i*t)*h)/(i*k)),c
    if not (S.expand((-1)**j*S.factorial(j)*c-i**j*det)==0): raise ValueError('identities check failed at original line 29')
    fall=S.prod(s-i*t-k for k in range(j))
    factor=S.cancel(t*i*(-1)**j*(s-i*t)*i**j*det/fall)
    if not (S.cancel(factor-det*{1:t,2:1,4:1/(1+t*t)}[j])==0): raise ValueError('identities check failed at original line 32')
    print("j",j,"angular order",2*j,"radial intertwining and flux PASS",det)
    print("scaled",S.factor(det.subs({b:y*e/2,p:y**3,t:a*y**2+y**6/4})))
# a witness to the central branch error independent of every spectral sum
x=S.Symbol("x")
if not (S.cancel((p*x/y-y*y*x).subs(p,y**3))==0): raise ValueError('identities check failed at original line 37')
if not (S.expand(((p**2*x**2-a*y*y)**2+2*j*p**2*x-y**4*((u*u-a)**2+2*j*u)).subs({p:y**3,u:y*y*x}))==0): raise ValueError('identities check failed at original line 38')
print("central site PASS")
