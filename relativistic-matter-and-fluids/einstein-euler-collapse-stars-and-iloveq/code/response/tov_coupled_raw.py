"""Covariant residuals in (t, log r, cos theta, phi), signature -+++."""
from itertools import product
from functools import lru_cache
import sympy as s
__author__ = "Jannik Schilling"
r,z,E,c,a,b,A,q=s.symbols('r z E c a b A q')
h,k,j,u,v,w,d=s.symbols('h k j u v w d')
h1,k1,j1,h2,k2,u1,v1=s.symbols('h1 k1 j1 h2 k2 u1 v1')
Y=(3*z*z-1)/2
T=1-z*z
f=1-2*c
B=c+b
N=B/f
D0=(a+b)/f
bg={r:r,E:E*N,c:a-c,b:2*b-(a+b)*N,a:2*a-A*(a+b)*N}
jets={h:h1,k:k1,j:j1,h1:h2,k1:k2,u:u1,v:v1,w:d,d:D0*(4*w+d)-3*d}
def D(g,extra=jets):
    return sum(s.diff(g,x)*y for x,y in (bg|extra).items() if x in g.free_symbols)
def zero(name,g):
    # Expand the exact polynomial numerator with FLINT to avoid expression swell.
    from flint import fmpq_mpoly_ctx, fmpq
    if g==0:return
    num=s.together(g).as_numer_denom()[0]
    syms=sorted(num.free_symbols,key=str)
    if syms and not num.has(s.log) and not any(p.exp.is_Integer is not True or p.exp<0 for p in num.atoms(s.Pow)):
        ctx=fmpq_mpoly_ctx.get(list(map(str,syms)))
        variables=dict(zip(syms,ctx.gens()))
        @lru_cache(None)
        def poly(t):
            if t.is_Symbol:return variables[t]
            if t.is_Rational:return fmpq(int(t.p),int(t.q))
            if t.is_Pow:return poly(t.base)**int(t.exp)
            if t.is_Add:return sum(map(poly,t.args))
            if t.is_Mul:
                v=1
                for arg in t.args:v=v*poly(arg)
                return v
            raise TypeError(t)
        if poly(num)==0:return
    t=s.cancel(g)
    if t!=0:
        raise ArithmeticError((name,s.factor(t)))
I=range(4)
M=s.diag(-E**2,r*r/f,r*r/T,r*r*T)
R2=r*r/E**2
F=R2*f*d*d/6
G=2*R2*(a+b)*w*w/3
o=-q*q*R2
P=o*v+h/2

def field(rot):
    # Coefficients in a formal perturbation parameter, no factorials.
    if rot:
        one=s.zeros(4)
        one[0,3]=one[3,0]=r*r*T*w
        two=s.diag(-2*E**2*h*Y+r*r*T*w*w,2*r*r*(-h+F+G)*Y/f,
                   2*r*r*(k-h)*Y/T,2*r*r*T*(k-h)*Y)
        g=[M,one,two]
        U=[s.Matrix([1/E,0,0,0]),s.zeros(4,1),
           s.Matrix([(-h*Y+R2*T*w*w/2)/E,0,0,0])]
        dp=[b,0,-(a+b)*(h+R2*w*w/3)*Y]
    else:
        one=s.diag(-E**2*h,-r*r*h/f,-r*r*k/T,-r*r*T*k)*Y
        one[0,1]=one[1,0]=-q*r*r*j*Y
        g=[M,one]
        U=[s.Matrix([1/E,0,0,0]),s.Matrix([-h*Y/2,q*f*u*Y,-q*T*v*s.diff(Y,z),0])/E]
        dp=[b,-(a+b)*P*Y]
    L=len(g)
    rho=[a]+[A*x for x in dp[1:]]
    inv=[M.inv()]
    for m in range(1,L):
        inv.append(-inv[0]*sum((g[i]*inv[m-i] for i in range(1,m+1)),s.zeros(4)))
    low=[sum((g[i]*U[m-i] for i in range(m+1)),s.zeros(4,1)) for m in range(L)]
    for m in range(L):
        zero("velocity",sum(U[i].dot(low[m-i]) for i in range(m+1))+int(m==0))
    def dx(t,i,m):
        if not t:return s.S.Zero
        if i==0:return 0 if rot else m*q*t
        if i==1:return D(t)
        if i==2:return s.diff(t,z)
        return s.S.Zero
    @lru_cache(None)
    def gamma(m,i,l,n):
        return s.cancel(sum(inv[p][i,t]*(dx(g[m-p][n,t],l,m-p)+dx(g[m-p][l,t],n,m-p)
                      -dx(g[m-p][l,n],t,m-p))/2 for p in range(m+1) for t in I if inv[p][i,t]))
    def residual(m,i,l):
        ric=sum(dx(gamma(m,t,i,l),t,m)-dx(gamma(m,t,i,t),l,m) for t in I)
        ric+=sum(gamma(p,t,t,n)*gamma(m-p,n,i,l)-gamma(p,t,l,n)*gamma(m-p,n,i,t)
                 for p in range(m+1) for t,n in product(I,repeat=2))
        source=sum((rho[p]-dp[p])*g[m-p][i,l]+2*(rho[p]+dp[p])*
                   sum(low[t][i]*low[m-p-t][l] for t in range(m-p+1)) for p in range(m+1))
        return s.factor(ric-source/r**2)
    if not rot:
        for i in I:
            zero("TOV",residual(0,i,i))
    # Independently form mixed stress tensor and its divergence.
    stress=[sum(((rho[p]+dp[p])*sum((U[t]*low[m-p-t].T for t in range(m-p+1)),s.zeros(4))
                for p in range(m+1)),s.zeros(4))+dp[m]*s.eye(4) for m in range(L)]
    def div(m,l):
        return s.factor(sum(dx(stress[m][t,l]/r**2,t,m) for t in I)+sum(
            (gamma(p,t,t,n)*stress[m-p][n,l]-gamma(p,n,t,l)*stress[m-p][t,n])/r**2
            for p in range(m+1) for n,t in product(I,repeat=2)))
    if rot:
        for i in I:
            for l in range(i,4):
                zero("drag",residual(1,i,l))
            zero("drag conservation",div(1,i))
        print("PASS first order rotation",flush=True)
        for i in I:
            for l in range(i,4):
                t=residual(2,i,l)
                if i==l==2:
                    yield "angular shear",t/M[2,2]-residual(2,3,3)/M[3,3]
                if i==l:
                    t=s.diff(s.cancel(t/M[i,i]),z)
                yield (i,l),t
            t=div(2,i)
            yield ("conservation",i),s.diff(t,z) if i==1 else t
    else:
        for i in I:
            for l in range(i,4):
                yield (i,l),residual(1,i,l)
            yield ("conservation",i),div(1,i)

def polar():
    eq=dict(field(False))
    rhs={j:-(1+(2*c+b-a)/f)*j+(h+k-4*(a+b)*v)/f,
         k:h+3*j+(N-1)*k-2*(a+b)*u,
         u:-3*u+(A*(P+N*f*u)+h/2+k-6*v)/f-u*(c-a)/f,
         v:2*(N-1)*v-u+j}
    rhs[h]=s.solve(eq[1,2],h1)[0].subs(k1,rhs[k])
    con=(2+3*c-a)*h-((-3*B+o*f)*j+(2-o-N*(3*c-1+b))*k+2*(a+b)*(o*v+N*f*u))
    hs=s.solve(con,h)[0]
    sub={jets[t]:y for t,y in rhs.items()}
    sub.update({k2:D(rhs[k],rhs),h2:D(rhs[h],rhs)})
    for name,e in list(eq.items())+[("constraint propagation",D(con,rhs))]:
        zero(name,s.cancel(e.xreplace(sub)).subs(h,hs))
    print("PASS polar metric, conservation, constraint propagation",flush=True)
def rotation():
    X=-2*N+(a+b-2*c)/B
    rhs={h:X*h-2*k/B+(N-1/(2*B))*F+(N+1/(2*B))*G,
         k:-2*N*h+(1+N)*(F+G),w:d,d:jets[d]}
    sub={h1:rhs[h],k1:rhs[k],k2:D(rhs[k],rhs),h2:D(rhs[h],rhs)}
    for name,e in field(True):
        zero(name,e.xreplace(sub))
    print("PASS rotational quadrupole",flush=True)
def exterior():
    Z,L=s.symbols('Z L')
    pot=2*f*(12+12*c+18*c**2+9*c**3)/(r*(2+3*c))**2
    def vac(g):
        return r*s.diff(g,r)-c*s.diff(g,c)+r/f*(L*s.diff(g,Z)+(pot+q*q)*Z*s.diff(g,L))
    K=(6+6*c+6*c*c)*Z/(r*(2+3*c))+L
    J=((2-6*c-3*c*c)*Z/(r*(2+3*c))+L)/f
    O=-q*q*r*r/f
    H=((-3*c+O*f)*J+(2-O-c/f*(3*c-1))*K)/(2+3*c)
    zero("Zerilli K",vac(K)-H-3*J-(c/f-1)*K)
    zero("Zerilli J",vac(J)+(1+2*c/f)*J-(H+K)/f)
    zero("matching",s.det(s.Matrix([K,J]).jacobian([Z,L]))-(2+3*c)/(r*f))
    # p=rho=0 on the physical-vacuum surface. The two sides have
    # identical first metric jets once J,K agree and delta p vanishes.
    zero("H junction",(((-3*B+o*f)*j+(2-o-N*(3*c-1+b))*k+
        2*(a+b)*(o*v+N*f*u))/(2+3*c-a)).subs({a:0,b:0,E**2:f,j:J,k:K})-H)
    print("PASS vacuum polar reduction and interface constraint")
def tide():
    X=-2*N+(a+b-2*c)/B
    rhs={h:X*h-2*k/B,k:-2*N*h}
    F1=(1-a+b)/f
    U=(5*a+9*b+(a+b)*A-6)/f-4*N*N
    zero("Hinderer",D(rhs[h],rhs)+F1*rhs[h]+U*h)
    z0=1/c-1
    log=-s.log(f)
    g=z0*z0-1
    H=3*g*log/2-3*z0+2*z0/g
    V=6+2/g-3*z0*log
    def dv(t):return -c*t.diff(c)
    for H0,V0,F0 in [(H,V,0),(c**3+c**4,-c**4,6*c**4)]:
        zero("exterior h",dv(H0)+(2*c/f+2)*H0+2*V0/c-(c/f-1/(2*c))*F0)
        zero("exterior v",dv(V0)+2*c/f*H0-(1+c/f)*F0)
    zero("growing",dv(dv(g))+dv(g)/f-(6/f+4*c*c/f**2)*g)
    y=s.Symbol('y')
    ratio=(dv(g)-y*g)/(y*H-dv(H))
    B0=2-y+2*c*(y-1)
    K=8*c**5*f**2*B0/(5*(2*c*(6-3*y+3*c*(5*y-8))
       +4*c**3*(13-11*y+c*(3*y-2)+2*c*c*(1+y))-3*f*f*B0*log))
    zero("k2 matching",K-4*c**5*ratio/5)
    print("PASS Hinderer, growing and decaying vacuum tide, exterior spin matching")
def junction():
    # log-radius graph displaced by eta on each side. In the first form
    # delta g_AB + eta Dg_AB, the shift is fixed by j. For the second form
    # also compare all coefficients of eta, its Hessian and D(delta g_AB).
    K0=(r*r,-E*E)
    eta=s.Symbol('eta')
    surf={a:0,b:0}
    H=((-3*B+o*f)*j+(2-o-N*(3*c-1+b))*k+2*(a+b)*(o*v+N*f*u))/(2+3*c-a)
    dk=H+3*j+(N-1)*k-2*(a+b)*u
    dh=dk-2*N*H-o*j
    jj=-(1+(2*c+b-a)/f)*j+(H+k-4*(a+b)*v)/f
    O=-q*q*r*r/f
    Hv=((-3*c+O*f)*j+(2-O-c/f*(3*c-1))*k)/(2+3*c)
    Kv=Hv+3*j+(c/f-1)*k
    Jv=-(1+2*c/f)*j+(Hv+k)/f
    Hprime=Kv-2*c/f*Hv-O*j
    def vac(g):
        return r*g.diff(r)-c*g.diff(c)+Jv*g.diff(j)+Kv*g.diff(k)
    def jump(name,inside,outside):
        zero(name,inside.subs(surf).subs(E,s.sqrt(f))-outside)
    jump("radial shift derivative",jj,Jv)
    for base,mult,dmult,bv,mv in zip(K0,(-k,H),(-dk,dh),(r*r,-f),(-k,Hv)):
        normal=r/s.sqrt(f)
        first=mult*base+eta*D(base)
        second=(dmult*base+mult*D(base)+H*D(base)/2)/(2*normal)+eta*D(D(base)/(2*normal))
        jump("induced metric",first,mv*bv+eta*vac(bv))
        jump("extrinsic curvature",second,(vac(mv*bv)+Hv*vac(bv)/2)/(2*normal)+eta*vac(vac(bv)/(2*normal)))
    zero("vacuum derivative",vac(Hv)-Hprime)
    # The induced connection, normal and shift agree, hence so do
    # the intrinsic Hessian of eta and tangential derivatives of the shift.
    zero("surface pressure", (P+N*f*u).subs({v:-(h/2+N*f*u)/o}))
    print("PASS physical-vacuum surface data and moving-interface coefficients")
def uniform():
    x,y0=s.symbols('x y0')
    y=1-x
    C=x*(2-x)/2
    P0=(y-y0)/(3*y0-y)
    def dr(t):return x*(2-x)*s.diff(t,x)/y
    Phi=(3*y0-y)/2
    zero("mass",dr(C)-2*C)
    zero("lapse",dr(Phi)/Phi-C*(1+3*P0)/y**2)
    zero("pressure",dr(P0)+(1+P0)*dr(Phi)/Phi)
    Y0=(1+x)/y
    H=s.sqrt(x/(2-x)**3)
    zero("Buchdahl tide",dr(H)/H-Y0)
    zero("Buchdahl ODE",dr(Y0)+Y0**2+((1-a+b)/f*Y0+
         (5*a+9*b-6)/f-4*N**2).subs({a:3*C,b:3*C*P0,c:C}).subs(y0,s.Rational(1,3)))
    zero("jump",Y0.subs(x,s.Rational(2,3))-3-2)
    zero("drag exponent",4*((s.sqrt(33)-1)/4)**2+2*((s.sqrt(33)-1)/4)-8)
    # Bounded Frobenius solution w=x^alpha F(x/2), F hypergeometric.
    alpha=(s.sqrt(33)-1)/4
    Z0,Z1,Z2=s.symbols('Z0 Z1 Z2')
    qx=2-x
    DD=x*qx/y
    T0=qx/y**2
    d0=DD*Z1
    zero("drag x reduction",s.diff(DD,x)*DD*Z1+DD**2*Z2+
         3*d0-T0*(4*Z0+d0)-T0*(x*x*qx*Z2+x*(3-4*x)*Z1-4*Z0))
    eq=qx*(alpha*(alpha-1)*Z0+alpha*x*Z1+x*x*Z2/4)+(3-4*x)*(alpha*Z0+x*Z1/2)-4*Z0
    gauss=x/2*(1-x/2)*Z2+(2*alpha+s.Rational(3,2)-(2*alpha+4)*x/2)*Z1-alpha*(alpha+3)*Z0
    zero("Gauss solution",s.expand(eq-x*gauss))
    L0=-2*qx
    zero("spin integrating factor",dr((x/qx)**2)+2*L0/(qx*y)*(x/qx)**2)
    print("PASS uniform-density TOV and limiting tidal solution with surface jump")

if __name__=="__main__":
    exterior()
    junction()
    tide()
    uniform()
    polar()
    rotation()
