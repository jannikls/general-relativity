"""Independently cleared rational identities. Run on the Linux worker only."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable Python optimization (-O, -OO or PYTHONOPTIMIZE).")

import sympy as S
from itertools import combinations
print('SymPy',S.__version__)
def check(label,z):
    f=S.fraction(S.together(z))[0]
    assert S.expand(f)==0, (label,S.factor(f))
    print('zero',label,flush=True)
a,b,c,x,y,m=S.symbols('a b c x y m')
def elliptic():
    # translate e2 to zero only in the metric calculation, to control expansion
    d=x-y
    for E in [(a,b,c),(a,S.Integer(0),c)]:
        def P(z):return S.prod(z-e for e in E)
        z=sum(E)-x-y+(P(x)+P(y))/d**2
        q=-4*P(x)*P(y)/d**4
        R=[(S.prod(e-h for h in E if h!=e)-(x-e)*(y-e))/d for e in E]
        if E[1]!=0:
            check('distance (cyclic)',R[0]**2-q-(z-a)**2)
            check('inverse', (c-b)*R[0]-(c-a)*R[1]+(b-a)*R[2]-2*(b-a)*(c-b)*(c-a)/d)
            # eliminate the square roots by factoring each cosine numerator
            for i,j in combinations(range(3),2):
                k=3-i-j
                F=S.factor(((R[i]+R[j])**2-(E[i]-E[j])**2)/4)
                print('half-angle numerator',i,j,F)
                if i==0: prod=F if j==1 else prod*F
                else:prod*=F
            check('W^2',prod-(q*d/4)**2)
        else:
            def metric(i,j):
                return S.diff(z,i)*S.diff(z,j)+S.diff(q,i)*S.diff(q,j)/(4*q)
            check('metric 11',metric(x,x)*P(x)-S.prod(R))
            check('metric 12',metric(x,y))
            check('metric 22',-metric(y,y)*P(y)-S.prod(R))
    P=lambda v:(v-a)*(v-b)*(v-c)
    H=lambda v,f:P(v)*f.diff(v,2)+P(v).diff(v)*f.diff(v)+(1-m*m/4)*v*f
    check('kernel',H(x,1/d)-H(y,1/d)+m*m/4)
    q=-4*P(x)*P(y)/d**4
    def lap(v,f): return P(v)*f.diff(v,2)+(P(v).diff(v)/2+P(v)*q.diff(v)/(2*q))*f.diff(v)
    F=S.Function('F')(x,y)
    check('separation',lap(x,d*F)-lap(y,d*F)-m*m*d*d*F/4-d*(H(x,F)-H(y,F)))
def three():
    A,B,w=S.symbols('A B w')
    R=[x+y,A,B,x-y]
    z=[x*y-t for t in [-1,-a,a,1]]
    dot=lambda i,j:(x*x-1)*(1-y*y)+z[i]*z[j]
    # trace of the four normalized rank-one spinor projectors
    pairs=sum(dot(i,j)*S.prod(R[k] for k in range(4) if k not in [i,j]) for i,j in combinations(range(4),2))
    t=S.prod(R)+pairs+dot(0,1)*dot(2,3)-dot(0,2)*dot(1,3)+dot(0,3)*dot(1,2)
    check('three-circle trace',t-2*(x*x-1)*((A+x+a*y)*(B+x-a*y)-(1-a)**2*(1-y*y)))
    b=1-a*a
    s=w*w; t=y*y
    L=lambda f:s*(1-s)*f.diff(w,2)-2*w**3*f.diff(w)+(1-t)*f.diff(y,2)-6*y*f.diff(y)
    grad=lambda f,g:s*(1-s)*f.diff(w)*g.diff(w)+(1-t)*f.diff(y)*g.diff(y)
    Ap=(w*y+a)**2+b*(1-s); Bp=(w*y-a)**2+b*(1-s)
    check('norm dA',grad(Ap,Ap)/4-Ap*s*(a*a+s*(b-t)))
    check('dA dB',grad(Ap,Bp)/4-s*((1-s)*(s*(t-b)**2-a*a*t)+(1-t)*(s*t-a*a)))
    check('A L(A)',L(Ap)/2-grad(Ap,Ap)/(4*Ap)+2*(s*s*(t-b)+a*w*y*(s+3)+3*s*t))
    U=S.symbols('U')
    # A,B in units of x
    A=U+a*w*y/U; B=U-a*w*y/U; D=A*B
    check('s cross', (B*grad(s,Ap)+A*grad(s,Bp))/(4*s*U)-2*s*(1-s)*(t-b-a*a*t/U**2))
    check('t cross', (B*grad(t,Ap)+A*grad(t,Bp))/(4*t*U)-2*s*(1-t)*(1-a*a/U**2))
    q=a*a*s*t/U**2
    check('scaled LU', -B*(s*s*(t-b)+a*w*y*(s+3)+3*s*t)-A*(s*s*(t-b)-a*w*y*(s+3)+3*s*t)+2*U*(s*s*(t-b)+3*s*t-q*(s+3)))
    check('C difference',(1+U)**2*(1-q)-4*D-(1-U)*(1+3*U+(3+U)*q))
    X=S.symbols('X')
    U=1-b*(1-t)*X/2
    q=a*a*X*t/U**2
    V=b*(1+3*U+(3+U)*q)/((1+U)*(1-q))
    check('V derivative at infinity',V.diff(X).subs(X,0)+b*b*(1-t)/4-4*b*a*a*t)
def axis():
    r,z,e=S.symbols('r z e',positive=True)
    R=lambda t:S.sqrt(r*r+(z-t)**2)
    chi=e*(z*z-r*r/2)
    # The full union [-1,1] contributes to the cross term only.
    U=S.log((R(1)+R(-1)-2)/(R(1)+R(-1)+2))/2
    N=-chi+e*((z-1)*R(-1)-(z+1)*R(1))/2+e**2*(r**4/4-2*r*r*z*z)
    p,q=chi.diff(r),chi.diff(z)
    f,g=1/r-U.diff(r),-U.diff(z)
    check('nonlinear radial',N.diff(r)-r*(p*p-q*q-f*p+g*q))
    check('nonlinear axial',N.diff(z)-r*(2*p*q-f*q-g*p))
def pair():
    t,u,v,r,g,d,mu,E,M=S.symbols('t u v r g d mu E M')
    F=lambda V,K,L,H: V*L**3+3*K**2*L**2/4-(V*H)**2-3*V*H*K*L-2*H*K**3
    P=S.Poly(F(1+u-v,t+u+v,S.Rational(1,3)-u+v,-t/2-t**3+(u+v)/2),u,v)
    I=P.coeff_monomial(1);J=P.coeff_monomial(u*v)/4
    m1,m2=[S.factor(P.coeff_monomial(l)/(4*I)) for l in (u,v)]
    check('I4',I-(1+3*t*t)**3/27)
    check('J',J-(3*t**6+30*t**4+3*t*t-4)/6)
    check('mass',m1+m2-9*t/(1+3*t*t))
    G=S.Function('G')(r)
    U=(g/d-g/r)**2/(8*G)
    K=U.diff(r,2).subs(r,d)
    check('spring',K-g*g/(4*G.subs(r,d)*d**4))
    delta=-mu*E*d/K
    check('grav',-2*mu*d*delta/(E*M**5)-8*mu**2*G.subs(r,d)*d**6/(g*g*M**5))
    # integrability perturbation at the midpoint, d' = d + E u
    check('BPS shift',((d+u*E)*(1-E*(d+u*E)**2/8)-d).diff(E).subs({E:0,u:d**3/8}))
    M=S.factor(m1+m2);mu=m1*m2/M;X=M*t*(t*t-1)/4
    A=mu**3*M*I/2
    print('m1 m2',m1,m2,'J',J)
    wall=lambda f:S.factor(f.subs(t,1))
    check('leading',wall(A)-S.Rational(64,2187))
    j=wall(J/(I*m1*m2));k=wall(A.diff(t)/A/X.diff(t))
    print('NLO explicit',j,'family drift',k,'sum',j+k)
    check('NLO',j+k-S.Rational(71,9))
    check('wall ratio',wall(A/(-mu/(4*M)))+S.Rational(32,27))
    print('t=2 ratio,mid,cm',*[S.factor(z.subs(t,2)) for z in [4*mu/M,-1/(16*X**4),-mu/(4*M*X**4)]])
    check('17/81',(4*mu/M).subs(t,2)-S.Rational(17,81))
elliptic();three();axis();pair();print('PASS')

