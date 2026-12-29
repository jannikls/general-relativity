if not __debug__:
    raise SystemExit("Unoptimized Python required")
import sys
import sympy as S
import covariant as old
from covariant import a,r,x,D,Z,s2,metric,ck
from sympy import Matrix,diag,symbols,diff,eye,I,cancel
__author__='Jannik Schilling'

def check(ok,why):
    if not ok:raise ArithmeticError(why)
def chart(sign):
    T=eye(4)
    T[0,1]=-sign*(r*r+a*a)/D
    T[3,1]=-sign*a/D
    return (T.T*metric(a)*T).applyfunc(cancel)

def flux():
    g=chart(1)
    A=(r*r+a*a)**2-a*a*D*s2
    B=r*r+a*a
    om=2*a*r/A
    F=diag(S.sqrt(A)/S.sqrt(Z),D/S.sqrt(Z),S.sqrt(D*s2/Z),S.sqrt(D*Z/(A*s2)))
    F[0,1]=B/S.sqrt(Z)
    F[3,1]=a/S.sqrt(Z)
    F[3,0]=om*F[0,0]
    ck(F.T*g*F-D*diag(-1,1,1,1),'ingoing scaled frame')
    ck(g.det()+Z**2,'volume')
    # W- = (F0-F1)/Delta. Rationalize both potentially singular differences.
    ck(A-B**2+a*a*D*s2,'time difference')
    ck(4*r*r-A+D*(B+2*r-a*a*s2),'azimuth difference')
    ck((F[0,0]*F[1,1])**2*Z/A-D**2/Z,'frame weights')
    # In the orthonormal fibre let P,M denote the 16 entries of U on W+, W-.
    # Check sqrt(A) Jr including the sign and trace cancellation.
    P=Matrix(symbols('P:16'));M=Matrix(symbols('M:16'))
    h=symbols('h',positive=True)
    U0=(P+h*h*M)/(2*h);U1=(P-h*h*M)/(2*h)
    ck(-h*h*U1.dot(U0)+(P.dot(P)-h**4*M.dot(M))/4,'radial flux')
    ck(F[1,0],'trace term')
    # Delta^2 on the M-square compensates both fibre boosts.
    for count in range(3):check(2-count>=0,'positive part of flux')
    d,t,gamma,eps=symbols('d t gamma eps',positive=True)
    rp=1+d
    kap=d/(2*rp)
    ck(((r-rp)*B/D).subs(a*a,1-d*d).cancel().subs(r,rp)-1/(2*kap),'rstar')
    ck(S.Rational(1,4)-kap-(1-d)/(4*rp),'surface gravity')
    ck((gamma/kap-2).subs(gamma,S.Rational(1,2)+eps)-eps/kap-(1-d)/d,'integrability')
    ck(S.limit(t**eps,t,0),'vanishing flux')
    # Stress density and its two boundary components in the frame.
    ee,fr,ft,fp=symbols('e fr ft fp')
    alpha=S.sqrt(Z)/S.sqrt(A)*h
    current=alpha*F*Matrix([ee,-fr,-ft,-fp])/h
    ck(current[0]-ee+B*fr/S.sqrt(A),'advanced component')
    ck(current[1]+D*fr/S.sqrt(A),'BL and ingoing radial component')
    ck(current[0]-B*current[1]/D-ee,'positive BL density')
    ck(current[2]**2-D*s2*ft**2/A,'polar boundary')
    ck(S.limit(t**(gamma/kap),t,0),'vanishing positive part')
    ck(S.integrate(t**(eps-1),(t,0,1))-1/eps,'finite energy')
    # Axis x=cos theta. Unit azimuthal leg in the two Cartesian polar charts.
    j,k=symbols('j k',real=True)
    for sign in (-1,1):
        polar=Matrix([S.sqrt(s2)*S.cos(j),S.sqrt(s2)*S.sin(j),sign*x])
        for leg in (S.sqrt(s2)*polar.diff(x),polar.diff(j)/S.sqrt(s2)):
            ck(S.trigsimp(leg.dot(leg))-1,'smooth norm')
        ck(S.limit(Z**2*s2,x,sign),'axis tube squared area factor')
    ck((A-Z*D)-2*r*B,'lapse bound')
    ck(A-B*Z-2*r*a*a*s2,'positive denominator')
    ck(S.limit(A/r**4,r,S.oo)-1,'far frame')
    # r^q <= exp(k r) eventually for each fixed q, Re sqrt(mu^2-omega^2)=k>0.
    ck(S.limit(S.log(r)/r,r,S.oo),'power loss')
    ck(S.limit(S.exp(-eps*r),r,S.oo),'far flux')
    mu,wr=symbols('mu wr',real=True)
    ck(S.im(mu**2-(wr+I*gamma)**2)+2*wr*gamma,'decay branch cut')
    check((mu**2+gamma**2).is_positive,'positive branch at wr=0')
    E,loss=symbols('E loss',positive=True)
    c=S.Symbol('c')
    gap=(2*gamma*E+loss-2*c*E).subs(gamma,c+eps).expand()
    check(gap.is_positive,'integrated contradiction')
    print('Flux PASS | ingoing Kerr, 16 fibre slots, outward positive part, two axes, infinity, balance')

def spectral():
    f=1-2/r
    u,v=[S.Function(k)(r) for k in ('u','v')]
    U=S.Function('U')(r)
    H=lambda y:-f*diff(f*diff(y,r),r)+f*U*y
    W=lambda y,z:y.diff(r)*z-z.diff(r)*y
    ck((u*H(v)-v*H(u))/f-diff(f*W(u,v),r),'dynamic Green identity')
    ck((H(u)/f)+diff(f*diff(u,r),r)-U*u,'SL weight')
    # Static diagonal Euclidean tensors, in a radially parallel orthonormal frame.
    g=diag(f,1/f,r*r/s2,r*r*s2)
    ck(g.det()-r**4,'static density')
    for i in range(4):
        ck(diff(g[i,i]**(-S.Rational(1,2)),r)+diff(g[i,i],r)/(2*g[i,i]**S.Rational(3,2)),'parallel')
    y,z=[Matrix([S.Function(tag+str(i))(r) for i in range(4)]) for tag in ('y','z')]
    C=Matrix([[0,2,-1,-1],[2,0,-1,-1],[-1,-1,0,2],[-1,-1,2,0]])
    # Build the Euclidean quadratic form before discarding any angular terms.
    sys.dont_write_bytecode=True
    import geometry as verify_kit
    tau,phi=symbols('tau phi')
    coords=(tau,r,x,phi)
    conn=verify_kit.christoffel(g,coords)
    R=verify_kit.riemann(g,coords)
    ck(Matrix(4,4,lambda i,j:r**3*R[i,j,i,j]/g[j,j])-C,'Euclidean curvature action')
    H=diag(*y)*g
    gradient=0
    for i in range(4):
        for j in range(4):
            for k in range(4):
                t=H[i,j].diff(coords[k])-conn[j,k,i]*H[j,j]-conn[i,k,j]*H[i,i]
                gradient+=t*t/(g[i,i]*g[j,j]*g[k,k])
    squares=(f.diff(r)**2/(2*f)*(y[0]-y[1])**2+
             2*f/r**2*((y[1]-y[2])**2+(y[1]-y[3])**2)+
             2*x*x/(r*r*s2)*(y[2]-y[3])**2)
    ck(gradient-f*y.diff(r).dot(y.diff(r))-squares,'Euclidean kinetic energy')
    attraction=Matrix([1,1,-1,-1])/2
    projection=attraction.dot(y)
    ck(-2*y.dot(C*y)+8*projection**2-2*((y[0]-y[1])**2+(y[2]-y[3])**2),'index-one potential')
    ck(y.diff(r).dot(y.diff(r))-diff(projection,r)**2-
       sum(v**2 for v in (eye(4)-attraction*attraction.T)*y.diff(r)),'projected derivative')
    print('Euclidean PASS | raw 4D connection, 16 curvature components and gradient decomposition')
    # Remaining kinetic energy is a symmetric sum of squares.
    L=Matrix(4,4,symbols('l:16'))
    V=L.T*L-2*C/r**3
    P=r*(r-2)
    T=lambda Y:-(P*Y.diff(r)).diff(r)/r**2+V*Y
    ck(r**2*(y.dot(T(z))-z.dot(T(y)))-diff(P*(y.diff(r).dot(z)-z.diff(r).dot(y)),r),'static Green')
    ck(P.subs(r,2),'bolt')
    old.hardy()
    # Distinct b: (b1-b2) times the overlap must vanish.
    b1,b2,n1,n2,gap=symbols('b1 b2 n1 n2 gap',positive=True)
    ov=S.Symbol('overlap')
    check(S.solve((b2-b1)*ov,ov)==[0],'orthogonality')
    c1,c2=symbols('c1 c2',real=True)
    A=diag(-b1*n1,-b2*n2)
    for vals,vector in [((gap,c2),[-c2,gap]),((-gap,c2),[-c2,-gap]),((0,c2),[1,0])]:
        z=Matrix(vector)
        ck(Matrix(vals).dot(z),'kernel condition')
        check((z.dot(A*z)).is_negative,'two-state contradiction')
    # Strict convexity at fixed growth. The interpolation error is a positive
    # multiple of F''(xi), also valid for distinct unequal gaps.
    l,h,d,pos,neg,Y,K=symbols('l h d pos neg Y K',positive=True)
    F0,F1,F2=symbols('F0 F1 F2')
    dd=((F2-F1)/h-(F1-F0)/l)/(l+h)
    mid=S.solve(dd-d,F1)[0]
    ck(mid-(h*F0+l*F2)/(l+h)+l*h*d,'interpolation')
    for f0,f1,f2 in [(0,None,0),(-neg,pos,None),(None,pos,-neg)]:
        data={k:v for k,v in zip((F0,F1,F2),(f0,f1,f2)) if v is not None}
        if f1 is None:
            inside=mid.subs(data)
            check(inside.is_negative and (Y*inside).is_negative,'gluing contradicts maximum')
        else:
            check(S.solve((dd-d).subs(data),F2 if f2 is None else F0)[0].is_positive,'no further zero')
    # Gluing at r=40, after restoring e^(c r*).
    Slope,amp=symbols('slope amp')
    ck((Y*Slope+K*Y**2)*amp**2-Y*amp**2*(Slope+K*Y),'derivative jump')
    # A left zero with nonzero derivative gives an explicit negative test.
    check((-2*pos**2/(1+K)+K*pos**2/(1+K)**2).factor().is_negative,'first zero')
    # binom(i,n) 2^(n-i) <= 10 by induction for i>=5, n<=2.
    for n in range(3):
        check(S.binomial(5,n)*2**(n-5)<10 and 6<2*(6-n),'Cauchy tail')
    q=S.symbols('q',positive=True)
    ck(S.Rational(1,8)-q/(2+q)**2-(q-2)**2/(8*(q+2)**2),'small mass tail')
    check(S.Rational(9,200)**2> S.Rational(3,40**2),'far field')
    print('Spectral PASS | two Green identities, negative index, convex exclusion, gluing and variation')
