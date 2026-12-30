"""Orthonormal 2+2 jet calculation. No external equation tables."""
import sympy as s
from functools import lru_cache

def check(tag,*terms):
    for i,f in enumerate(terms):
        e=s.cancel(s.together(f)) if tag.startswith('regularized') else s.cancel(s.expand(f))
        if e!=0:
            raise ArithmeticError((tag,i,s.factor(e)))
    print('PASS',tag,len(terms))

ell=s.Symbol("ell",integer=True,positive=True)
L2=ell*(ell+1)
q,R,U,W,mu,nu,D,mp,nd,np=s.symbols('q R U W mu nu D mp nd np')
# R=1/r, D=8 pi rho
g=1+q
mass=(R**2+U**2-W**2)/2
gauss=2*mass-g*D/2
dot={R:-U*R,U:-q*D/2-U**2+W*nu-mass,W:U*(nu-W),
     D:-g*D*(mu+2*U),mu:np-mu**2+nu**2+gauss,nu:nd}
prime={R:-W*R,U:W*(mu-U),W:-D/2-W**2+U*mu+mass,
       D:-g*D*nu/q,mu:mp,nu:np}
def jet(name):
    x,t,p,tt,pt,pp=s.symbols(name+' '+name+'t '+name+'p '+name+'tt '+name+'pt '+name+'pp')
    dot.update({x:t,t:tt,p:pt-mu*p+nu*t})
    prime.update({x:p,t:pt,p:pp})
    return x,t,p,tt,pt,pp
C,Ct,Cp,Ctt,Cpt,Cpp=jet('C')
K,Kt,Kp,Ktt,Kpt,Kpp=jet('K')
P,Pt,Pp,Ptt,Ppt,Ppp=jet('P')
A,At,Ap,*_=jet('A')
B,Bt,Bp,*_=jet('B')
O,Ot,Op,*_=jet('O')
F=C+K
eta=jet("eta")[0]
Y,Y2,Y3,H,J=s.symbols('Y Y2 Y3 H J')
# geodesic sphere frame at one arbitrary point
dot.update({Y:0,Y2:0,Y3:0})
prime.update({Y:0,Y2:0,Y3:0})
maps=[dot,prime,{Y:R*Y2,Y2:R*(H-L2*Y/2),Y3:R*J},
                {Y:R*Y3,Y2:R*J,Y3:R*(-H-L2*Y/2)}]
def d(i,f):
    return sum(s.diff(f,z)*maps[i][z] for z in s.sympify(f).free_symbols if z in maps[i])
I=range(4)
sign=[-1,1,1,1]
def conn(i,j,k): # <e^k, nabla_i e_j>
    if i<2:
        return (nu,mu)[i] if j+k==1 else 0
    if j==i and k<2:return (U,-W)[k]
    if k==i and j<2:return (U,W)[j]
    return 0
def grad(i,tensor,*indices):
    out=d(i,tensor(*indices))
    for pos,a in enumerate(indices):
        for k in I:
            v=conn(i,a,k)
            if v:out-=v*tensor(*indices[:pos],k,*indices[pos+1:])
    return out
cache=lru_cache(None)
@cache
def h(i,j):
    if i==j:return (F-2*eta,F,K,K)[i]*Y
    return -P*Y if i+j==1 else 0
@cache
def dc(a,i,j): # all lower
    return (grad(i,h,a,j)+grad(j,h,a,i)-grad(a,h,i,j))/2
@cache
def dr(a,b,i,j):
    return grad(i,dc,a,j,b)-grad(j,dc,a,i,b)
@cache
def ric(i,j):
    return sum(sign[a]*dr(a,i,a,j) for a in I)
# First retain the trace perturbation, holding chi fixed (GMG 86).
def tracefree():
    global eta
    check('trace-free angular constraint',ric(2,3)+eta*R**2*J,
          ric(2,2)-ric(3,3)+2*eta*R**2*H)
    eta=s.S.Zero
    for func in (h,dc,dr,ric):func.cache_clear()
tracefree()
T=[D,q*D,q*D,q*D]
tr=D*(1-3*q)
scalar=sum(sign[i]*ric(i,i)-h(i,i)*(T[i]+sign[i]*tr/2) for i in I)
def G(i,j):
    return s.expand(ric(i,j)-(tr*h(i,j)+(sign[i]*scalar if i==j else 0))/2)
u=[-1,0,0,0]
du=[F*Y/2,(B-P/2)*Y,A*R*Y2,A*R*Y3]
def stress(i,j):
    return D*(g*(du[i]*u[j]+u[i]*du[j])+q*h(i,j))+T[i]*O*Y*int(i==j)
def divergence(t,j):
    def bg(a,b):return T[a] if a==b else 0
    return sum(sign[i]*(grad(i,t,i,j)-sum(sign[a]*(dc(a,i,i)*bg(a,j)+dc(a,i,j)*bg(i,a)
                       +h(i,a)*grad(i,bg,a,j)) for a in I)) for i in I)
def raw():
    vdiv=-dot[U]+nu*W+prime[W]-mu*U
    v2=W**2-U**2
    check('background orbit and sphere',-2*(dot[U]-nu*W+U**2)-(2*vdiv+3*v2-R**2)-D,
          -2*(prime[W]-mu*U+W**2)+2*vdiv+3*v2-R**2-q*D,
          prime[U]-mu*W+U*W,vdiv+v2-gauss-q*D)
    check('normalization',2*du[0]-h(0,0))
    # independently transcribed GMG (A1)-(A9), barotropic, eta=0
    sc=-2*(2*nu**2+D-6*mass-2*U*(mu-U))*F+(L2-2)*R**2*C+3*mu*Ct+4*(mu-U)*Kt-(5*nu-2*W)*Cp-2*(2*mu*nu-2*(mu-U)*W+mp-nd)*P
    sk=g*U*Ct+(4*U+q*(mu+2*U))*Kt-W*(1-q)*Cp-(nu+2*W*q)*Kp-(2*(R**2-W**2+q*D/2)-q*(L2*R**2+2*U*(2*mu+U)-D))*F-(L2-2)*R**2*g*C/2+2*(-mu*W*(1-q)+(nu+W)*U*g)*P
    sp=2*nu*F+2*mu*P+Cp
    cg=-W*Ct+U*Cp-(mu-2*U)*Kp+((L2+2)*R**2+2*U*(2*mu+U)-2*W*(2*nu+W)+D*(q-1))*P/2
    co=(L2*R**2+2*U*(2*mu+U)-D)*F-(L2-2)*R**2*C/2+2*(nu*U+(mu+U)*W)*P+U*Ct+(mu+2*U)*Kt+W*Cp-2*W*Kp
    ca=2*mu*F+2*nu*P+Ct+2*Kt
    eo=-Ot-g*(Bp+Pp/2)-g*(-L2*R**2*A+(Ct+3*Kt)/2+(nu+2*W-nu/q)*(B+P/2))
    eb=g*(Bt-Pt/2)+q*Op-g*((Cp+Kp)/2+(q*(mu+2*U)-mu)*(B-P/2))
    ea=-At+F/2+q*(mu+2*U)*A-q*O/g
    check('Euler 0,1,2,3',*(divergence(stress,j)-e for j,e in enumerate([D*Y*eo,D*Y*eb,-g*D*R*Y2*ea,-g*D*R*Y3*ea])))
    # solve the evolution and reconstruction equations in triangular order
    sub={Pt:-sp,Ctt:Cpp+2*(mu-U)*Pp-sc,Ktt:q*Kpp-2*q*U*Pp-sk,
         B:(Kpt+cg)/(D*g),O:(-Kpp+2*U*Pp+co)/D,A:(Pp+ca)/(2*D*g)}
    sub[Ppt]=d(1,-sp)
    e={(i,j):s.expand(G(i,j)-stress(i,j)) for i in I for j in range(i,4)}
    for ij,f in e.items():
        check('Einstein '+str(ij),f.xreplace(sub))
    # extreme spin projections use only the angular trace-free part
    for b in (-1,1):
        m=[1,b*s.I]
        proj=sum(m[i-2]*m[j-2]*b**(a+c)*dr(a,i,c,j) for a in range(2) for c in range(2) for i in (2,3) for j in (2,3))
        check('Weyl '+str(b),proj+2*(F-b*P)*R**2*(H+s.I*b*J))
    return sub,eo,eb,ea

def conservation(sub,eo,eb,ea):
    # Differentiate the three constraints, commuting frame derivatives.
    third,thirdp=s.symbols('Kppp Kppt')
    prime[Kpp]=third
    prime[Kpt]=thirdp
    dot[Kpp]=d(1,d(0,Kp))-mu*Kpp+nu*d(0,Kp)
    dot[Kpt]=d(1,sub[Ktt])-mu*Kpt+nu*Ktt
    for z in A,B,O:
        sub[dot[z]]=d(0,sub[z]).xreplace(sub)
        sub[prime[z]]=d(1,sub[z]).xreplace(sub)
    check('on-shell conservation',*(e.xreplace(sub) for e in [eo,eb,ea]))



def similarity():
    # t=y^2 where cy is the ratio of frame derivatives of a similarity scalar.
    t,a,h,n=s.symbols('t a h n')
    H=(1+q*a)/(1-a)
    N=t*n
    m=N-2*(1+q*a)/g
    l=1-a+m-q*N
    w=q*a*N-1
    da=m*(1-q*t*a*a)+q*a*t*h*(1-H)-l*a
    dh=h*(2-g*N-2*q*a*N-2*l)
    dt=2*t*l
    L=lambda f:s.diff(f,t)*dt+s.diff(f,a)*da+s.diff(f,h)*dh
    n0=(2*(1+q*a)/g-g*h/(1-a))/(t-1)
    def red(f):return s.factor(s.together(f.subs(n,n0)))
    check('CSS energy, Euler, U prime, W dot, W prime, U dot',
          -2*a+2-g*N+g*(m+2*a),dh/h+2*l+2*w+g*N,
          red(da+(l+w)*a-m+a),w+1-q*a*N,
          red(w+1+q*t*h-q*t*a*m-q*t*h*H),
          red(da+l*a+a*a*(q*N-1)+q*h+a*a-n+h*H))
    # Gauss relation, commutation on y and definition of the area radius
    dN=L(t*n0)
    dm=dN-2*q*da/g
    Z=1+q*t*(2*h*H-a*a)
    check('CSS curvature and integrability',
          red(t*(l*m+dm+a*(q*N-1)*m)-dN-w*N+t*m*m-q*N*N-2*t*h*H+g*t*h),
          l+w-a*(q*N-1)-m+q*N,red(L(Z)+2*(w+1)*Z))
    hs=2*(1-a)*(1+q*a)/g**2
    Pson=(1-q*q)*n*n+(q-3-a*(5*q+1))*n+a*(3*q+1)+2
    numerator=2*(1+q*a)/g-g*h/(1-a)
    check('sonic compatibility',numerator.subs(h,hs),
          (dt*n-L(numerator)).subs({t:1,h:hs})-2*Pson/g)
    lam=s.symbols('lambda')
    # coefficient of the singular derivative after eliminating psi prime
    bs=w-2*lam*(1-a)-l-a*(q*N-1)-4*a-q*(m+2*a)+N+2
    check('sound index',bs.subs(t,1)-2*(1-a)*(1-lam))

def implementation(sub):
    from scaled import equations
    lam,c,y,a,h,n,m,l,H0,da,dN=s.symbols('s c y a h n m l H0 da dN')
    k,p,u,v,z,sp,sv,sz=s.symbols('k p u v z sp sv sz')
    t=y*y
    Q=c*c
    b=lam*(1-a)
    w=Q*a*t*n-1
    V=l+a*(Q*t*n-1)
    def second(f,r,Sr):
        return Sr+2*b*r+(b*b-lam*da)*f+V*(r+b*f)
    Z=1+Q*t*(2*h*H0-a*a)
    rules={q:Q,R**2:Z,W:1,U:c*y*a,mu:c*y*m,nu:Q*t*n,D:2*Q*t*h,
           mp:c*y*((l+w)*m+dN-2*Q*da/(1+Q)),nd:c*y*Q*(dN+a*(Q*t*n-1)*t*n),
           K:Q*t*k,Kp:Q*t*p,Kpp:Q*t*(sp+w*p),Kt:c**3*y**3*(p+b*k),
           Ktt:Q**2*t**2*second(k,p,sp),
           C:Q**2*t**2*u,Cp:Q**2*t**2*v,Cpp:Q**2*t**2*(sv+w*v),
           Ct:c**5*y**5*(v+b*u),Ctt:Q**3*t**3*second(u,v,sv),
           P:c**3*y**3*z,Pp:c**3*y**3*sz,Pt:Q**2*t**2*(sz+b*z)}
    r=equations(ell,Q,lam,t,a,h,n,m,l,H0,da,dN,k,p,u,v,z,p,sp,v,sv,sz)
    check('scaled solver versus GMG',r[0],r[2],
          *((sub[jet]-jet).xreplace(rules)-Q**2*t**j*row for jet,j,row in
            [(Ktt,1,r[1]),(Ctt,2,r[3]),(Pt,2,-r[4])]))

def indices():
    from scaled import equations
    lam,t,a,h,n,m,l,H0,da,dN=s.symbols('s t a h n m l H0 da dN')
    x=s.symbols('k p u v z')
    dx=s.symbols('dk dp du dv dz')
    r=s.Matrix(equations(ell,q,lam,t,a,h,n,m,l,H0,da,dN,*x,
        *[df+((lam+i)*l-lam)*f for i,f,df in zip((ell,ell,ell+2,ell+2,ell+1),x,dx)]))
    A=r.jacobian(dx)
    check('characteristic pivots',A.det()-(1-t)*(1-q*t))
    xi=s.symbols('xi')
    I=(r.jacobian(x)+xi*A).subs({t:0,l:1,m:a,da:0,dN:0})
    check('centre indices',I.det()-xi**2*(xi+2*ell+1)**2*(xi+ell+1+lam*(1-a)+2*a))
    rs=(r[1]+2*q*t*a*r[4]).diff(x[1])
    check('sound residue',rs.subs({t:1,m:n-2*(1+q*a)/g,l:1-a+(1-q)*n-2*(1+q*a)/g})-2*(1-a)*(1-lam))
    rc=(r[3]-2*(m-a)*r[4]).diff(x[3])
    N=s.symbols('N')
    check('cone residue',rc.subs({t:1/q,n:q*N})-
          (q*a*N-1-2*lam*(1-a)-l-a*(q*N-1)-3*m+5*q*N-2-2*(m-a)))

sub,eo,eb,ea=raw()
conservation(sub,eo,eb,ea)
similarity()
implementation(sub)
indices()

def exceptional():
    # Keep the lapse/trace freedom at both exceptional degrees.
    global scalar,eta
    base={(i,j):s.expand(G(i,j)-stress(i,j)) for i in I for j in range(i,4)}
    eta=s.Symbol('eta')
    du[0]=(F/2-eta)*Y
    for func in (h,dc,dr,ric):func.cache_clear()
    scalar=sum(sign[i]*ric(i,i)-h(i,i)*(T[i]+sign[i]*tr/2) for i in I)
    e=eta;ep=d(1,e);et=d(0,e)
    delta={(0,0):-2*U*(U+2*mu)*Y*e,(0,1):2*U*Y*ep,
           (1,1):Y*((-2*q*D-(L2+2)*R**2+2*W**2+4*W*nu)*e+2*U*et+2*W*ep),
           (2,3):0}
    for i,z in [(2,Y2),(3,Y3)]:
        delta[0,i]=R*z*e*(U+mu)
        delta[1,i]=R*z*((W-nu)*e-ep)
        delta[i,i]=Y*((-(1+2*q)*D+(1-L2/2)*R**2+U**2+2*U*mu-W**2+
                   2*W*nu+2*np+2*nu**2)*e+(U+mu)*et+(W+2*nu)*ep+d(1,ep))
    div=[D*Y*eo,D*Y*(eb+g*ep),-g*D*R*Y2*(ea-e),-g*D*R*Y3*(ea-e)]
    for degree in (0,1):
        rules={ell:degree,H:0,J:0}
        if not degree:rules.update({Y:1,Y2:0,Y3:0})
        full={ij:s.expand(G(*ij)-stress(*ij)).xreplace(rules) for ij in base}
        check('polar ell='+str(degree)+' Einstein, free eta',
              *((full[ij]-base[ij]-delta[ij]).xreplace(rules) for ij in base))
        check('polar ell='+str(degree)+' Euler, free eta',
              *((divergence(stress,j)-div[j]).xreplace(rules) for j in I))
        if degree==0:spherical(full)
def spherical(full):
    from spherical import rows
    y,yt,yp,ytt,ypt,ypp=jet('y')
    b,bt,bp,btt,bpt,bpp=jet('b')
    rules={C:-2*b-6*y,K:2*y,eta:-(1+q)*b-2*y,P:0,B:0,A:0,O:g*b}
    for j,w in list(rules.items()):
        for i in (0,1):
            rules[d(i,j)]=d(i,w)
            if j in (eta,C,K,P):
                rules[d(1,d(i,j))]=d(1,d(i,w))
                if i==0:rules[d(0,d(i,j))]=d(0,d(i,w))
    check('comoving energy and Euler',eo.subs(ell,0).xreplace(rules),
          (eb+g*d(1,eta)).xreplace(rules))
    E01,E11=[s.expand(full[i,1].xreplace(rules)) for i in range(2)]
    x,a,h,n,m,l,H0,S,u=s.symbols('x a h n m l H0 s u')
    t=x**2/q
    N=t*n
    ds=S*(1-a)
    da=m*(1-q*t*a*a)+q*a*t*h*(1-H0)-l*a
    dy,db,du=rows(q,S,t,a,h,n,m,l,H0,y,b,u)
    db=db/(1-t);du=du/(1-t)
    c=u-a*(y+q*b)
    cp=du-da*(y+q*b)-a*(dy+q*db)
    w=q*a*N-1
    v=l+a*(q*N-1)
    vals={R**2:1+x*x*(2*h*H0-a*a),U:x*a,W:1,nu:q*N,mu:x*m,D:2*x*x*h,
          yt:x*c,yp:dy,bt:x*(db+ds*b),bp:db,ypt:x*(cp+(l+w)*c),ytt:x*x*(cp+(ds+v)*c)}
    # The field identities for da and log W use the CSS density constraint.
    ss={q:s.Rational(1,3),m:N-2*(1+q*a)/g,H0:(1+q*a)/(1-a),
        h:(1-a)*(2*(1+q*a)/g-(t-1)*n)/g}
    def red(f):
        return s.cancel(f.xreplace(vals).subs(l,1-a+m-q*N).xreplace(ss).subs(q,s.Rational(1,3)))
    check('radial mixed and normal evolution',red(E01),red(E11))
    def ind(sound):
        rows0=s.Matrix([dy,(1-t)*db,(1-t)*du])
        rows0[0]*=1-t
        r=(rows0.jacobian([y,b,u])/(2*l)).subs(l,1-a+m-q*N).xreplace(ss).subs(q,s.Rational(1,3))
        if not sound:return r.subs({x:0,a:-1}).applyfunc(s.cancel)
        return (-r.subs(x,s.sqrt(3)/3)).applyfunc(s.cancel)
    c0=ind(False);r=ind(True);j=s.Symbol('j')
    check('spherical centre kernel, determinant, sound rank',*(c0*s.Matrix([1,-3,2*S])),
          (j*s.eye(3)-c0).det()-j*(j+s.Rational(3,2))*(j+S-s.Rational(1,2)),
          *list(r[0,:]),*list(r[1,:]+r[2,:]))
exceptional()

# Odd sector. Third derivatives on the unit sphere satisfy the Ricci
# commutator on dY. Keep the two unconstrained components independent.
h2,h3=s.symbols('h2 h3')
maps[2].update({H:R*h2,J:R*(h3+(1-L2/2)*Y3)})
maps[3].update({H:R*h3,J:R*(-h2+(1-L2/2)*Y2)})
X,Xt,Xp,*_=jet('X')
V,Vt,Vp,*_=jet('V')
beta,bt,bp,*_=jet('beta')
S=[0,0,Y3,-Y2]
@cache
def h(i,j):
    a,b=sorted((i,j))
    return R*(X,V)[a]*S[b] if a<2<=b else 0
for func in (dc,dr,ric):func.cache_clear()
scalar=sum(sign[i]*ric(i,i) for i in I)
du=[beta*R*x for x in S]
def odd(i,j):
    return D*(g*(du[i]*u[j]+u[i]*du[j])+q*h(i,j))
curl=(d(1,R**2*X)-d(0,R**2*V)+nu*R**2*X-mu*R**2*V)/R**4
div=-Xt+Vp-mu*X+nu*V
def projected(i,j):
    if j<2:return 0
    if i<2:
        return R*S[j]*((L2-2)*R**2*(X,V)[i]-R**2*d(1-i,curl)-2*D*g*u[i]*beta)/2
    return R**2*div*([[J,-H],[-H,-J]][i-2][j-2])
check('odd Einstein',*(G(i,j)-odd(i,j)-projected(i,j) for i in I for j in range(i,4)))
check('odd Euler',*(divergence(odd,j)-D*g*R*S[j]*(bt-q*(mu+2*U)*beta) for j in I))
f,ft,fp,ftt,fpt,fpp=jet('wave')
r0=d(1,f/R)/(L2-2)
r1=d(0,f/R)/(L2-2)
wave=-ftt+fpp+nu*fp-mu*ft-(L2*R**2-6*mass+D*(1-q)/2)*f
check('odd reconstruction',-d(0,r0)+d(1,r1)-mu*r0+nu*r1,
      (d(1,R**2*r0)-d(0,R**2*r1)+nu*R**2*r0-mu*R**2*r1-R**3*f)*(L2-2)/R-wave)

def check_chart():
    def coeff(q,t,a,n):
        g=1+q
        m=t*n-2*(1+q*a)/g
        l=1-a+m-q*t*n
        da=(1-a)*((1+q*a)*t*n-((3*q+1)*a+2)/g)
        F=-(n*n*t*(a*q*g*(t-1)+q*q*(1-3*t)+q*(t-1)+4*t-2)
            +n*(a*(3*q+1-(13*q+3)*t)+(2*q-8)*t+2)+2*(3*q+1)*a+4)/g
        return m,l,da,F
    t,a,n=s.symbols('t a n')
    m,l,da,F=coeff(q,t,a,n)
    H=(1+q*a)/(1-a)
    h=(1-a)/g*(2*(1+q*a)/g-(t-1)*n)
    Df=lambda v:2*t*l*v.diff(t)+da*v.diff(a)+F*v.diff(n)/(t-1)
    Z=1+q*t*(2*h*H-a*a)
    check('regularized background and angular expansion',
          da-m*(1-q*t*a*a)-q*a*t*h*(1-H)+l*a,
          Df(h)-h*(2-g*t*n-2*q*a*t*n-2*l),
          Df(Z)+2*q*a*t*n*Z,
          l-da/(1-a)-Df(Z)/(2*Z)-(1-q*t*n))
check_chart()
def current_algebra():
    # Real symmetric coefficients. Split a complex field into complex
    # coordinates and their independent conjugates. Dimension is immaterial.
    v=s.Matrix(s.symbols('v0:4'));z=s.Matrix(s.symbols('z0:4'))
    p=s.Matrix(s.symbols('p0:4'));r=s.Matrix(s.symbols('r0:4'))
    M=s.Matrix(4,4,s.symbols('m0:16'))
    B0=s.Matrix(4,4,s.symbols('b0:16'))
    x,dx,S,T0=s.symbols('x dx S T0')
    Q=M+M.T+x*s.eye(4)
    div=(r.T*Q*v+z.T*Q*p+dx*z.T*v)[0]
    lhs=(z.T*(Q*p+B0*v+S*v)+(Q*r+B0*z+T0*z).T*v)[0]
    check('symmetric matrix current, one spatial direction',
          lhs-div-(z.T*(B0+B0.T+(S+T0-dx)*s.eye(4))*v)[0])
    # Null transport hierarchy. Pair a field with its conjugate.
    D0,D1,F0,H0,lH,e=s.symbols('d d1 f h logh eps')
    u,w,a,c=s.symbols('u w a c')
    def dz(u,w,S):
        return w+F0*u, ((S-1-2*D1)*w+H0*u)/D0
    du,dw=dz(u,w,S);da,dc=dz(a,c,T0)
    lw=-lH-2*F0-e
    flux=H0*u*a-D0*w*c
    variation=lw*flux+H0*(lH*u*a+du*a+u*da)-D1*w*c-D0*(dw*c+w*dc)
    check('axial conjugate bilinear flux',
          variation+e*H0*u*a-(2-S-T0+3*D1-D0*lw)*w*c)
    # First commutation uses Q W1 = D' W1 - P psi.
    d2,df,p0,f0=s.symbols('d2 df p0 f0')
    check('axial transport',d2*u+2*D1*(w+F0*u)-p0*(F0*f0+u)
          +D0*df*u-F0*(D1*u-p0*f0)-2*D1*w+(p0-d2-D1*F0-D0*df)*u)
def gauge_dipole():
    x,a,n,v,S=s.symbols('x a n v s')
    k=-1+a*x*x;d=1-k;l=d+2*x*x*n-(3+k)/2
    Z=1+x*x*n
    chi=1/x+v*x
    dz=lambda f:l/d*s.diff(f,x)
    D0=S*chi+x*dz(chi)
    b=dz(chi)-x*D0
    trace=-(S-2)*D0+dz(b)+b*2/(x*d)
    metric=-chi+x*x*d*d/Z*(k/d*D0-dz(chi)/(x*d))
    lead=s.series(trace,x,0,0).removeO().expand().coeff(x,-1)
    check('dipole gauge factor',s.series(metric,x,0,2).removeO().subs(
          v,s.solve(lead,v)[0]).subs(a,4*n/5)+x*(n+(2*S-1)**2))
current_algebra()
gauge_dipole()

for degree in (0,1):
    sublow={ell:degree,H:0,J:0,h2:0,h3:0}
    if degree==0:sublow.update({Y2:0,Y3:0})
    check('axial ell='+str(degree)+' Einstein',
          *((G(i,j)-odd(i,j)-projected(i,j)).xreplace(sublow) for i in I for j in range(i,4)))
    check('axial ell='+str(degree)+' Euler',
          *((divergence(odd,j)-D*g*R*S[j]*(bt-q*(mu+2*U)*beta)).xreplace(sublow) for j in I))
