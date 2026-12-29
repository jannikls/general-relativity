import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Orthonormal 2+2 jet calculation. No external equation tables."""
import sympy as s
from functools import lru_cache

def check(tag,*terms):
    for i,f in enumerate(terms):
        e=s.cancel(s.expand(f))
        if e!=0:
            raise ArithmeticError((tag,i,s.factor(e)))
    print('PASS',tag,len(terms))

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
maps=[dot,prime,{Y:R*Y2,Y2:R*(H-3*Y),Y3:R*J},
                {Y:R*Y3,Y2:R*J,Y3:R*(-H-3*Y)}]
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
    sc=-2*(2*nu**2+D-6*mass-2*U*(mu-U))*F+4*R**2*C+3*mu*Ct+4*(mu-U)*Kt-(5*nu-2*W)*Cp-2*(2*mu*nu-2*(mu-U)*W+mp-nd)*P
    sk=g*U*Ct+(4*U+q*(mu+2*U))*Kt-W*(1-q)*Cp-(nu+2*W*q)*Kp-(2*(R**2-W**2+q*D/2)-q*(6*R**2+2*U*(2*mu+U)-D))*F-2*R**2*g*C+2*(-mu*W*(1-q)+(nu+W)*U*g)*P
    sp=2*nu*F+2*mu*P+Cp
    cg=-W*Ct+U*Cp-(mu-2*U)*Kp+(8*R**2+2*U*(2*mu+U)-2*W*(2*nu+W)+D*(q-1))*P/2
    co=(6*R**2+2*U*(2*mu+U)-D)*F-2*R**2*C+2*(nu*U+(mu+U)*W)*P+U*Ct+(mu+2*U)*Kt+W*Cp-2*W*Kp
    ca=2*mu*F+2*nu*P+Ct+2*Kt
    eo=-Ot-g*(Bp+Pp/2)-g*(-6*R**2*A+(Ct+3*Kt)/2+(nu+2*W-nu/q)*(B+P/2))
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

def newtonian():
    sub,eo,eb,ea=raw()
    conservation(sub,eo,eb,ea)
    implementation(sub)
    # X=x_N, v=c V, alpha -> 1. D_X = X d/dX.
    X,V,dV,density,Gx,lam=s.symbols('X V DV d Gx lambda')
    phi,f1,f2,b,b1,z,z1,o,o1=s.symbols('phi Dphi DDphi b Db z Dz o Do')
    c=s.symbols('c')
    adv=lambda f,df: X*lam*f+(X+V)*df
    # r=1 units at the jet. r^2 4 pi rho/q = density, Gx=D_X log density_physical
    # exact leading contractions in the filtered jet ring
    C4,C4p,C5t,P3,P3p,P4t=s.symbols('C4 C4p C5t P3 P3p P4t')
    rules={q:c*c,R:1,W:1,U:c*V,mu:c*dV,nu:-c*c*Gx,D:2*c*c*density,
           K:-2*c*c*phi,Kp:-2*c*c*f1,Kpp:-2*c*c*(f2-f1),Kt:-2*c**3*adv(phi,f1),
           C:c**4*C4,Cp:c**4*C4p,Ct:c**5*C5t,P:c**3*P3,Pp:c**3*P3p,Pt:c**4*P4t,A:c*z,At:c*c*(adv(z,z1)+V*z),
           B:c*b,Bp:c*b1,Bt:c*c*adv(b,b1),O:o,Ot:c*adv(o,o1),Op:o1}
    def lead(e,p):
        f=s.cancel(e.xreplace(rules)/c**p)
        num,den=s.fraction(f)
        for pol in (num,den):
            if any(k%2 for k, in s.Poly(pol,c).monoms()):raise ValueError('odd power')
        if den.subs(c,0)==0:raise ValueError('singular scaling')
        return f.subs(c,0)
    check('Euler-Poisson projections',
          lead((sub[O]-O)*D/2,2)-(f2+f1-6*phi-density*o),
          lead(-eo,1)-(adv(o,o1)+b1+(2+Gx)*b-6*z),
          lead(eb,2)-(adv(b,b1)+dV*b+o1+f1),
          lead(-ea,2)-(adv(z,z1)+V*z+phi+o))
    # q=0 in the exact similarity chart. X=y(1-a), V=y*a, d=t*h.
    t,a,h,n=s.symbols('t a h n')
    l=-1-a+t*n
    da=t*n-2-l*a
    check('Newtonian background',
          l*(1-a)-da-(1-a),
          2*(1-a)-t*n+(l*a+da)+2*a,
          (l*a+da-n+h/(1-a)).subs(n,(2-h/(1-a))/(t-1)))

def lift():
    # Inverse of the leading projection. k/q=f, chi/q^2=c4, psi/q^(3/2)=p3.
    X,V,u,Du,j,d0,G,DG,L=s.symbols('X V u Du j d G DG L')
    f,p,o,b,z,db,do=s.symbols('f p o b z db do')
    y=X+V
    deriv={X:X,V:u,u:Du,j:d0-j,d0:d0*(2-G),G:DG,
           f:p,p:6*f-p-2*d0*o,b:db,o:do,z:(f/2-o-(V+L*X)*z)/y}
    def dx(v):return s.expand(sum(v.diff(i)*w for i,w in deriv.items()))
    def T(v):return X*L*v+y*dx(v)
    # radial and temporal Euler equations and the differentiated background
    motion=s.solve([T(b)+u*b+do-p/2,T(o)+db+(2-G)*b-6*z],[do,db])
    bg=s.solve([dx(u+y*(2-G)),dx(G-y*u-j)],[Du,DG])
    def reduce(v):
        v=s.cancel(v.xreplace(motion).xreplace(bg))
        return s.factor(v.subs(d0,X*j/y).subs(j,G-y*u).subs(u,y*(G-2)))
    # (93), (95), (89), (88), then (87)
    p3=s.expand((2*d0*b-dx(T(f))+T(f)+(u-2*V)*p)/3)
    dp3=4*d0*z-2*u*f-2*T(f)
    dc4=s.expand(-X*L*p3-y*dp3-2*G*f-2*u*p3)
    tt=T(T(f))-V*T(f)
    c4=s.expand((tt-dx(p)+p+4*V*T(f)-dc4-(G+2)*p-(4*j-2*V*V-6)*f+2*(V-u)*p3)/2)
    sc=-2*(2*d0-6*j-2*V*(u-V))*f+4*c4+4*(u-V)*T(f)+2*dc4-2*(-2*(u-V)+Du-u)*p3
    check('inverse Newtonian lift',reduce(dx(p3)-dp3),reduce(dx(c4)-dc4),
          reduce(dx(dc4)-dc4+2*(u-V)*dp3-sc))
def axial():
    # GMG (63), (67), (74) with a conserved baryon coordinate.
    d0=3-2/g
    rate=(1-9*q)/(3*g)
    b,rho,r=s.symbols('b rho r',positive=True)
    beta=b**s.Rational(2,3)*rho**(-q/g)
    J=-3*g*b**s.Rational(5,3)/5
    check('axial dipole',1-rate-2*d0/3-2*q/g,2-rate-5*d0/3,
          beta.diff(rho)*(-g*rho*(mu+2*U))-q*(2*U+mu)*beta,
          s.powsimp(J.diff(b)*r*r*rho**(1/g)+r*r*g*rho*beta,force=True).simplify())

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
    r=equations(Q,lam,t,a,h,n,m,l,H0,da,dN,k,p,u,v,z,p,sp,v,sv,sz)
    check('scaled solver versus GMG',r[0],r[2],
          *((sub[jet]-jet).xreplace(rules)-Q**2*t**j*row for jet,j,row in
            [(Ktt,1,r[1]),(Ctt,2,r[3]),(Pt,2,-r[4])]))

def indices():
    from scaled import equations
    lam,t,a,h,n,m,l,H0,da,dN=s.symbols('s t a h n m l H0 da dN')
    x=s.symbols('k p u v z')
    dx=s.symbols('dk dp du dv dz')
    r=s.Matrix(equations(q,lam,t,a,h,n,m,l,H0,da,dN,*x,
        *[df+((lam+i)*l-lam)*f for i,f,df in zip((2,2,4,4,3),x,dx)]))
    A=r.jacobian(dx)
    check('characteristic pivots',A.det()-(1-t)*(1-q*t))
    xi=s.symbols('xi')
    I=(r.jacobian(x)+xi*A).subs({t:0,l:1,m:a,da:0,dN:0})
    check('centre indices',I.det()-xi**2*(xi+5)**2*(xi+3+lam*(1-a)+2*a))
    rs=(r[1]+2*q*t*a*r[4]).diff(x[1])
    check('sound residue',rs.subs({t:1,m:n-2*(1+q*a)/g,l:1-a+(1-q)*n-2*(1+q*a)/g})-2*(1-a)*(1-lam))
    rc=(r[3]-2*(m-a)*r[4]).diff(x[3])
    N=s.symbols('N')
    check('cone residue',rc.subs({t:1/q,n:q*N})-
          (q*a*N-1-2*lam*(1-a)-l-a*(q*N-1)-3*m+5*q*N-2-2*(m-a)))

if __name__=='__main__':
    indices()
    similarity()
    newtonian()
    lift()
    axial()

