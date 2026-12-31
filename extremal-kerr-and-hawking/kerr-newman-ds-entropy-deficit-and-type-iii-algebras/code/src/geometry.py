if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
"""SymPy identities. Only definitions from metric, no package imports."""
import sympy as s
def check(v):
    r=s.cancel(v)
    if r!=0: raise ValueError(r)
def test(p):
    if not p:raise ValueError(p)
print('Sympy',s.__version__)
u,v,j,q,r,a,m,x,y,Q,t,z=s.symbols('u v j q r a m x y Q t z')
B=u*(1-u)+q*q
C=q**4+4*j**2
U=(B**2+4*j*j*(1-u))/(4*u)
F=B*(3*u*u-u+q*q)+4*j*j
W=u*v
check(4*(U-U.subs(u,v))/(u-v) - ((1-u-v)**2-2*q*q-W-C/W))
check(4*(U.diff(u)+U.diff(u).subs(u,v))-2*4*(U-U.subs(u,v))/(u-v)-(u-v)**2*(1-C/W**2))
check(4*u*u*U.diff(u)+F)
check(F.diff(u)+2*u*(1-6*u+6*u*u-2*q*q))
X=1+a*a
H=(r*r+a*a)*(1-r*r)+Q**2-2*m*r
M=m/X**2
p={u:(r*r+a*a)/X,j:a*M,q:Q/X}
check((4*u*(U-M**2)).subs(p)-(H*(H+4*m*r))/X**4)
for var,goal in [(u,H.diff(r)/(4*(r*r+a*a))),(q,Q*r/(r*r+a*a)),(j,a*(1-r*r)/(r*r+a*a))]:
    check((U.diff(var).subs(p)/(2*M)-goal).subs(m,s.solve(H,m)[0]))
print('mass-area law, all three first-law derivatives, divided difference, temperature sum and fold derivative OK')
h1=H.subs(r,x); h2=H.subs(r,y)
elim=s.solve([h1,h2],(m,Q**2),dict=True)[0]
zeta=(x+y)**2-X
w=((x*x+a*a)*(y*y+a*a))/X**2
half=(1-(x*x+y*y+2*a*a)/X)/2
check((w-C.subs(p)/w-2*M*zeta/(x+y)).subs(elim))
check((half**4-(Q/X)**2*half**2-(a*M)**2-half**2*zeta**2/(4*X**2)).subs(elim))
check(((h1.diff(x)*(y*y+a*a)+h2.diff(y)*(x*x+a*a))-(y-x)**2*(x+y)*zeta).subs(elim))
print('area-product deviation, polynomial gap, signed temperature numerator OK')
for xx,yy in [(s.Rational(31,100),s.Rational(7,10)),(s.Rational(3,10),s.Rational(71,100))]:
    a2=(xx+yy)**2-1
    for sign in (-1,1):
        pp={x:xx,y:yy,a:sign*s.sqrt(a2)}
        fix=lambda term:s.cancel(term.subs(elim).subs(pp))
        d=fix(half); J=fix(a*M); q2=fix(Q**2/X**2)
        test(q2>0 and fix(h1.diff(x))>0 and fix(h2.diff(y))<0)
        check(d**4-q2*d*d-J**2)
        residual=[s.factor(d**4-i*d**2-k**2) for i,k in [(q2*(1+a2)**2,J),(q2,J*(1+a2)),(q2,J*(1+a2)**2)]]
        test(all(val<0 for val in residual))
        print('warm',xx,yy,'spin sign',sign,'wrong Q, J*Xi, J*Xi^2',*residual)
for U0 in [s.Rational(1,8),s.Rational(1,6),s.Rational(1,4),s.Rational(3,10)]:
    rr=s.sqrt(U0)
    hh=H.subs({a:0,Q**2:U0*(1-3*U0),m:rr*(1-2*U0)})
    check(hh.subs(r,rr));check(hh.diff(r).subs(r,rr))
    print('static double u',U0,'Hsecond',hh.diff(r,2).subs(r,rr),'outer-pair squared-half-gap test (coincident)',(1-2*U0)**2/4-U0*(1-3*U0))
# Independent Sturm counts after removing endpoints. For the last sign
# compare the stationary equation at a proposed envelope zero.
def strict(expr):
    num,den=s.cancel(expr).as_numer_denom()
    P=s.Poly(num*den,t)
    while P.eval(0)==0:P=P.exquo(s.Poly(t,t))
    while P.eval(1)==0:P=P.exquo(s.Poly(1-t,t))
    test(P.eval(s.Rational(1,2))>0 and P.count_roots(0,1)==0)
    return P.degree()
for n in [2,3,4]:
    D=n+3; k=(D-1)//2; eps=D-1-2*k
    b=s.cancel((1-t**(n+2))/(1-t**n))
    w=1+t**(n+1)
    target=s.cancel((b-t*b.diff(t))/(1-t**(n+1)))
    L=s.cancel((n+1)*b-w*target)
    print('D',D,'Sturm reduced degrees edge,Y,L,Y^2 L^(n-1)-n^(n-1)',*[strict(f) for f in (b**(n+1)-w**2,target,L,target**2*L**(n-1)-n**(n-1))])
    # Differentiate squared ratio on exact double-root manifold, locate all extrema.
    Q2=r**(2*n)*(1-s.Rational(n+2,n)*r*r)
    rat=(1-2*r**(n+1))**2/((n+1)**2*Q2)
    num=s.cancel(rat.diff(r)).as_numer_denom()[0]
    roots=s.Poly(num,r).intervals(eps=s.Rational(1,10**58))
    rr=[(l+h)/2 for (l,h),mult in roots if 0<l and s.Rational(n*n,(n+1)*(n+2))<l*l<h*h<s.Rational(n,n+2)]
    test(len(rr)==1)
    rho=rr[0]
    print('Nariai rho, ratio, coefficient',*[s.N(e,30) for e in (rho,s.sqrt(rat.subs(r,rho)),2*s.pi*s.sqrt(rat.subs(r,rho)))])
    floor=(s.S.One if eps else s.Rational(1,n+2))/((n+1)*(2**(k-1)*(n+2))**s.Rational(1,n+1))
    print('MP conservative floor',s.N(floor,17))
    for T in (s.Rational(1,4),s.Rational(1,2),s.Rational(3,4)):
        # scale r by cosmological radius. Unknowns u=y^2, m=mu/y^n, q=q_metric^2/y^(2n)
        f=1-u*r*r-m/r**n+q/r**(2*n)
        pair=lambda g:g.subs(r,T)+g.subs(r,1)
        sol=s.solve([f.subs(r,1),f.subs(r,T),pair(f.diff(r))],(u,m,q),dict=True)[0]
        test(sol[q]>0 and f.diff(r).subs(sol).subs(r,T)>0)
        d=1-(1+T**(n+1))*sol[u]**s.Rational(n+1,2)
        RN=d/((n+1)*s.sqrt(sol[q]*sol[u]**n))
        test(0<RN<1)
        # z=a^2/y^2. Horizon function and signed gravity via its derivative.
        h=(1-u*r*r)*(r*r+z)**k*r**(eps-2)
        Y=s.cancel(s.solve(h.subs(r,T)-h.subs(r,1),u)[0])
        K=s.cancel((1-u*r*r)*h.diff(r)/(2*h))
        poly=s.Poly(s.cancel(pair(K).subs(u,Y)).as_numer_denom()[0],z)
        found=[]
        for (lo,hi),mul in poly.intervals(eps=s.Rational(1,10**48)):
            if lo<=0 or lo==hi:continue
            val=(lo+hi)/2
            yy=Y.subs(z,val)
            if not (0<yy<1):continue
            vals={z:val,u:yy}
            if not K.subs(vals).subs(r,T)>0:continue
            test(K.subs(vals).subs(r,1)<0 and poly.eval(lo)*poly.eval(hi)<0)
            # Use explicit area, then flat equal-spin extremality: a_f/r_f=sqrt(n/(2-eps))
            y0=s.sqrt(s.N(yy,54)); rot=y0*s.sqrt(s.N(val,54))
            area=(r*y0)**(eps-1)*((r*r*yy+rot**2)/(1+rot**2))**k
            loss=1-pair(area)
            J=h.subs(vals).subs(r,1)*y0**n*rot/(1+rot**2)**(k+1)
            alpha=s.sqrt(s.Rational(n,2-eps))
            rf=(J/(alpha*(1+alpha**2)**k))**s.Rational(1,n+1)
            MP=2*loss/((n+1)*rf**n*(1+alpha**2)**k)
            test(floor<MP<1)
            found.append((s.N(val,16),s.N(MP,18)))
        test(len(found)==1)
        print('warm t',T,'RN',s.N(RN,18),'MP scaled spin^2, ratio',found)
print('PASS')
