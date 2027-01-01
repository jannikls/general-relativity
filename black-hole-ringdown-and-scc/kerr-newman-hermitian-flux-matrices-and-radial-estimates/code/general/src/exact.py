"""Direct physical normalization, rational operations over FLINT multivariate QQ."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import time,resource,socket
from flint import fmpq_mpoly_ctx, fmpq,ctx
ctx.threads=1
names="r Q a w L m u s d M E".split()
ctxp=fmpq_mpoly_ctx.get(names)
gens=ctxp.gens()
one=ctxp.constant(1)
class F:
    def __init__(self,x=0,y=one):
        if isinstance(x,F):
            self.n,self.d=x.n,x.d
            return
        x=one*x
        assert y!=0
        g=x.gcd(y) if y!=1 else one
        self.n,self.d=x//g,y//g
    def __add__(x,y):
        if isinstance(y,Z): return NotImplemented
        y=F(y)
        return F(x.n*y.d+x.d*y.n,x.d*y.d)
    __radd__=__add__
    def __neg__(x): return F(-x.n,x.d)
    def __sub__(x,y): return x+(-y)
    def __rsub__(x,y): return -x+y
    def __mul__(x,y):
        if isinstance(y,Z): return NotImplemented
        y=F(y)
        return F(x.n*y.n,x.d*y.d)
    __rmul__=__mul__
    def __truediv__(x,y):
        y=F(y)
        return F(x.n*y.d,x.d*y.n)
    def __rtruediv__(x,y): return F(y)/x
    def __pow__(x,n): return F(x.n**n,x.d**n)
    def __eq__(x,y):
        if isinstance(y,Z): return y==x
        y=F(y)
        return x.n*y.d==y.n*x.d
    def diff(x,k="r"):
        j=names.index(k)
        return F(x.n.derivative(j)*x.d-x.n*x.d.derivative(j),x.d**2)
    def at(x,**kw):
        g=[F(kw.get(n,t)) for n,t in zip(names,gens)]
        assert all(t.d==one for t in g)
        v=[t.n for t in g]
        return F(x.n.compose(*v),x.d.compose(*v))
    def __repr__(x): return f"({x.n})/({x.d})"
class Z:
    def __init__(self,x=0,y=0):
        if isinstance(x,Z):
            self.x,self.y=x.x,x.y
        else: self.x,self.y=F(x),F(y)
    def bar(x): return Z(x.x,-x.y)
    def __add__(x,y):
        y=Z(y)
        return Z(x.x+y.x,x.y+y.y)
    __radd__=__add__
    def __neg__(x): return Z(-x.x,-x.y)
    def __sub__(x,y): return x+(-y)
    def __rsub__(x,y): return -x+y
    def __mul__(x,y):
        y=Z(y)
        return Z(x.x*y.x-x.y*y.y,x.y*y.x+x.x*y.y)
    __rmul__=__mul__
    def norm(x): return x.x**2+x.y**2
    def __truediv__(x,y):
        y=Z(y)
        t=x*y.bar()
        return Z(t.x/y.norm(),t.y/y.norm())
    def diff(x,k="r"): return Z(x.x.diff(k),x.y.diff(k))
    def __eq__(x,y):
        y=Z(y)
        return x.x==y.x and x.y==y.y
    def __repr__(x): return f"{x.x} + i*{x.y}"
I=Z(0,1)
r,Q,a,w,L,m,u,s,d,M,E=map(F,gens)
q=Q**2
D=1-q
b=2*Q/D
C=3/(2*Q)
beta=b*Q
z=a*w
Delta=r**2-2*r+a**2+q
V=w*(r**2+a**2)-a*m
K=L**2-(b*z)**2+2*beta*m*z
N=((L-C)**2*(K-C**2+2)**2-((b*z)**2-2*beta*m*z)*K**2
   +K*(2*(7+8*q-8*q**2)*z**2/D**2-14*m*z/D)
   +4*L/Q*((2*q-3)*(2*q-1)*z**2/D**2+(4*q-3)*m*z/D)
   +3/(4*q)*((16*q**2+16*q-39)*z**2/D**2+(39-32*q)*m*z/D))
def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def adj(A):
    (t,v),(x,y)=A
    return [[y,-v],[-x,t]]
def dagger(A): return [[Z(x).bar() for x in col] for col in zip(*A)]
def add(*matrices):
    return [[sum(x) for x in zip(*rows)] for rows in zip(*matrices)]
def scale(k,A): return [[k*x for x in row] for row in A]
def deriv(A,k="r"): return [[x.diff(k) for x in row] for row in A]
def check(A): assert all(x==0 for row in A for x in row)
def diag(v): return [[v,0],[0,v]]

def radial():
    # Normalized state (w,w#), not (w,b w#). D times its ODE matrix.
    alpha=Z(b*w*(r-q),C-L)
    gamma=Z(b*w*(r-q),C+L)
    P=V+beta*w*Delta
    H=Z(2*Delta.diff(),-2*P)
    A=[[Z(),Delta*alpha],[gamma,-H]]
    row=[[Z(1),Z()]]
    for j in range(3):
        transport=Z((1-j)*Delta.diff(),-V-P)
        row=add(scale(Delta,deriv(row)),mul(row,A),scale(transport,row))
    # Solve one component of the Hermitian conservation equation; then
    # verify the entire matrix ODE without any division by gamma.
    p,h=row[0]
    x=-I*p.bar()
    y=-I*h.bar()
    v=-(Delta*y.diff()+Delta*alpha.bar()*x-H.bar()*y)/gamma
    B=[[x,y.bar()],[y,v]]
    assert B==dagger(B)
    check(add(scale(Delta,deriv(B)),mul(dagger(A),B),mul(B,A)))
    pol=[x.x,y.x,y.y,v.x]
    assert all(f.d.unused_gens() is not None and
               all(j==1 or e==0 for j,e in enumerate(f.d.degrees())) for f in pol)
    print("B physical basis, degrees", [f.n.degrees()[0] for f in pol],
          "numerator sizes",[len(f.n.to_dict()) for f in pol])
    assert [f.n.degrees()[0] for f in pol]==[6,6,7,8]
    minus=y.norm()-x.x*v.x
    assert minus==(16*q*w**2+N)*Delta**4
    assert minus!=(16*q*w**2+N.at(m=-m))*Delta**4
    for f in [x.x+8*V*(V**2+(r-1)**2),y.x,y.y,v.x]:
        assert f.n % Delta.n == 0
    print("PASS Hermitian, transport, -det=8c Delta^4, horizon, wrong m rejected")
    F0=4*V**2-K*Delta
    E0=4*V**2-3*K*Delta
    for f,t in zip(pol,[-F0*P-E0*V,-Delta*F0*L,Delta*F0*b*w*(r-q),-Delta*(F0*P-E0*V)]):
        assert all(i[3]+i[4]+i[5]<3 for i in (f-t).n.monoms())
    assert P**2-((b*w*(r-q))**2+L**2)*Delta==V**2-K*Delta
    assert all(i[3]+i[4]+i[5]<6 for i in (N-K**3).n.monoms())
    # Null outgoing covector at infinity; power on r is 6,7,8.
    def high(f,j):
        return F(ctxp.from_dict({(0,)+i[1:]:v for i,v in f.n.terms() if i[0]==j}),f.d)
    X,Y,T=high(pol[0],6),high(pol[2],7),high(pol[3],8)
    assert X+2*Q*Y+q*T==-8*D*w**3
    assert X+Y/Q==Y+T/Q==0
    assert (1/Q-Q)**2==D**2/q
    print("PASS cubic symbol, degree-six N, incoming flux and outgoing null direction")
    with open("matrix.txt","x") as f:
        for label,t in zip(("B11","Re B21","Im B21","B22"),pol):
            print(label,"=",t,file=f)
    return pol

def angular():
    h=1-u**2
    def A(e):
        v=e*(z*(1+beta)-m/h)
        return [[v,C-L+e*z*b*u],[(C+L+e*z*b*u)/h,4*u/h-v]]
    def build(e,sgn):
        mat=A(e)
        def cov(row):
            return add(deriv(row,"u"),mul(row,mat))
        bot=[[h,F(0)]]
        for j in range(3):
            bot=add(cov(bot),scale(e*(z+sgn*m/h),bot))
        other=A(-e)
        top=scale(1/other[1][0],add(cov(bot),scale(-other[1][1],bot)))
        T=top+bot
        residual=add(deriv(T,"u"),mul(T,mat),scale(-1,mul(other,T)))
        if sgn==1:
            assert any(x!=0 for x in residual[0])
            return
        check(residual)
        for row in T:
            for v in row:
                assert (Q**5*D**5*h**3).n % v.d == 0
        return T
    T,U=build(1,-1),build(-1,-1)
    build(1,1)
    assert mul(U,T)==diag(N) and mul(T,U)==diag(N)
    assert U==adj(T)
    reflect=lambda B:[[(-1)**(i+j)*f.at(u=-u) for j,f in enumerate(row)] for i,row in enumerate(B)]
    assert reflect(T)==U and reflect(A(1))==scale(-1,A(-1))
    print("PASS both angular intertwiners, both squares=N, adjugate, reflection, denominators, wrong ladder rejected")
    with open("angular.txt","x") as f:
        for i,row in enumerate(T):
            for j,t in enumerate(row): print(i,j,t,file=f)

def limits():
    K0=L**2-(b*z)**2
    g=(1-2*q)/Q
    N0=(L-C)**2*(K0-C**2+2)**2-(b*z)**2*(K0**2-(2*C**2-g**2)*K0
          -g*(3/q-2)*L+F(117)/(16*q**2)-3/q-3)
    assert N.at(m=0)==N0
    print("PASS cross check (axisymmetric N)")
    # Rational parametrization avoids any truncated square-root series:
    # L = sign*(C+Q E) implies L^2-C^2=3E+q E^2.
    alpha=z**2-m*z
    X=3*E
    spin2=X**2*(X+2)**2-8*X*(alpha*(5*X+6)-12*z**2)+144*alpha**2+144*w**2
    spin1=(X+2)**2-4*alpha
    for sign,scaleQ,target in [(1,9/q,spin2),(-1,q/9,spin1)]:
        T=F(0)
        for i,v in N.n.terms():
            t=ctxp.from_dict({i[:4]+(0,)+i[5:]:v})
            T+=F(t,N.d)*(sign*(C+Q*E))**i[4]
        T=scaleQ*T+(144*w**2 if sign==1 else 0)
        assert T.d.subs({"Q":0})!=0
        assert T.at(Q=0)==target
        print("PASS branch",sign,"limit",target)
if __name__=="__main__":
    start=time.monotonic()
    print("symbolic")
    radial()
    angular()
    limits()
    print("PASS seconds",time.monotonic()-start,"RSS_KiB",resource.getrusage(0).ru_maxrss)
