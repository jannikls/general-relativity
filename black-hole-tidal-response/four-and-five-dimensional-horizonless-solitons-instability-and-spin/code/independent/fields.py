"""Rebuild fields from the cited source functions using SymPy polynomial rings."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import prod
from itertools import combinations
print('sympy',sp.__version__)
def same(tag,left,right):
    if left!=right: raise ArithmeticError(tag,str(left-right)[:300])
    print('identity',tag,'terms',len(left) if hasattr(left,'__len__') else 1)
def sym(v):
    return [sum(prod(t) for t in combinations(v,i)) for i in range(1,5)]
def running():
    # 2510.05217 (2.11)-(2.16). Use independent m and N throughout.
    _,m,N,a,b,c,r,u=ring('m N a b c r u',QQ)
    R=m+1; h=N-m; d=N**2-m**2
    z=r+m; X=z-N-u; Y=z+N+u; Xi=X*Y; G=r**2+d-u**2
    s=a+b+c; H=a*b+b*c+c*a; L=a*b*c
    # q_i = h*a_i ; lcm of denominators in gamma and mu
    g=L*(2*R-m-N)-2*R*s; F=(4*R)**2-g**2
    mu=g*X**2*(Y-2*N)-4*R*h*s*z*X+2*R*h*L*((m-N-2*u)*X-2*h*Y)
    nu=g*X-4*R*h*L
    source=(4*R)**2*G*Y*prod(X+h*i*j for i,j in combinations([a,b,c],2))-mu**2
    W=source.exquo(X**2)
    same('running shear',nu*G-mu,-2*d*L*X*(r-1))
    # recover M0,D0 by differentiating the reduced polynomial at r=u=0
    def coefficient(i,j):
        out=W
        for t in [r]*i+[u]*j: out=out.diff(t)
        return out.evaluate(r,0).evaluate(5,0)/int(sp.factorial(i)*sp.factorial(j))
    # evaluation drops generators, embed back in original ring
    M0=W.ring.from_expr(coefficient(3,0).as_expr())/4
    D0=W.ring.from_expr(coefficient(2,1).as_expr())/4
    same('running M0',M0,4*R**2*(2*m+h*H)+2*g*R*h*s+h*g**2)
    printed=-8*R**2*N+2*g*R*h*L
    same('D0 minus printed',D0-printed,4*R**2*h*H)
    e,f,k,t=sym([g+4*R*i for i in (a,b,c)]+[4*L-3*g-4*R*s])
    same('running current',e,4*L)
    same('running cubic',k,e*(F+2*M0))
    same('running dipole',4*(D0**2-M0**2),d*(t-F*f+F**2)-4*F*d*d*L**2)
    same('running metric',W,G*(F*G+4*M0*r+4*D0*u+d*(f-2*F)+4*d*d*L**2)-4*d*d*L**2*(r-1)**2)
def star():
    # 2510.05200 (2.7)-(2.10). Use n^2 as generator and m_ij directly.
    _,m,n,s,r,v=ring('m n s r v',QQ)
    def pm(i,j,sign): return (m+1)**i+sign*s**(j//2)*(m-1)**i
    def sub(i,j): return pm(i,j,-1)
    def add(i,j): return pm(i,j,1)
    d=n-m*m; p2=1+d; G=r*r+d-n*v*v; R=r-m*v
    L=add(1,6); B=sub(2,6); rad=sub(1,6)**2-4*s**3*p2
    E=sub(1,0)**2-4*p2
    F=(1-s)**3*B*L**2
    # F1*(1-s)B L², F2² after removing prefactor, Z*(1-s)² L²
    U=G*(1-s)*B*L**2+s*(2*m*sub(2,4)*L**2*R +
      8*s*s*n*((1-s)*(m*m-1)*L-m*sub(2,8))*R+
      E/2*(L**2*(v*sub(2,4)-add(2,4))+4*s*s*n*(add(2,8)-v*sub(2,8))))
    Y=2*(1-s*s)*B*R+s*s*E*(sub(1,2)-v*add(1,2))
    Z=G*(1-s)**2*L**2+rad*((1-s*s)*(2*m*R+E*v/2)+E/2*(1+s*s))
    W=(U*Z-n*s*rad*Y**2).exquo(L**2)
    a=2*s-sub(1,4)
    e,f,k,t=sym([a]*3+[8*s-3*a])
    same('star radicand',rad,L**2-4*s**3*n)
    same('star current',e,8*s)
    I=d*d*e**2*s*rad/16
    same('star twist squared',4*I,s**3*E**2*rad)
    A=m*sub(2,4)*L**2+4*s*s*n*((1-s)*(m*m-1)*L-m*sub(2,8))
    M4=2*(1-s)**2*(s*A+B*(1+s)*rad*m)
    D4=-2*(1-s)**2*(s*(m*A+d*(sub(2,4)*L**2-4*s*s*n*sub(2,8)))+B*(1+s)*rad*n)
    same('star cubic',2*k*s*rad,e*(2*F+M4))
    same('star dipole',D4**2-n*M4**2,4*n*d*(t*s*s*rad**2-f*s*rad*F+F**2)-16*n*I*F)
    same('star metric',W,G*(G*F+M4*r+D4*v+d*(f*s*rad-2*F)+4*I)-4*I*(r-1)**2)
def grs():
    # 0708.3845 (4.17)-(4.22) with Q explicitly eliminated. x=cos theta.
    _,P,p,X,Y,r,x=ring('P p X Y r x',QQ)
    d=p**2-1; t=P-d; Q=d*(1+P) # numerator of seed q
    a=1+X; b=1+Y # boost coshes squared
    G=r*r-p*p*x*x+d
    A=G+2*P*(r-1+p*p*(1+x)); B=t*G+2*Q*(r-1+p*p*(1-x))
    C2=4*(1+P)*p*p*d*d*(r-1+(1+P)*(1-x))**2
    G0=(A*G*t*t-C2).exquo(B)
    W=A*B*a*b-A*G*t*(a*Y+b*X)+G*G0*X*Y
    H=P*(P+1)
    J=d*d*H*a*b
    same('GRS spin from twist',p*p*J,P*(P+1)*p*p*d*d*a*b)
    M2=P*t+Q*(1+X+Y); D2=p*(P*t-Q*(1+X+Y))
    m=H*a*b; U=t*(P+1)*X*b; V=t*(P+1)*Y*a; Z=H*X*Y
    e2=6*m-2*(U+V+Z)
    e4=(m-U-V+Z)**2-4*Q**2*a*b*X*Y
    same('GRS cubic',m-U-V-Z+2*t*(P+1)*X*Y,t+M2)
    same('GRS dipole',D2**2-M2**2,d*(e4-e2*t+t*t)-4*J*t)
    same('GRS metric',W,G*(t*G+2*M2*r+2*D2*p*x+d*(e2-2*t)+4*J)-4*J*(r-1)**2)
def flow():
    # Extended 4x4 Killing block, outputs are the (t,phi) metric and torus volume.
    w=iter(sp.symbols('w:10')); K=sp.zeros(4)
    for i in range(4):
        for j in range(i,4): K[i,j]=K[j,i]=next(w)
    b,l=sp.symbols('b l')
    S=sp.eye(4); S[3,0]=b; S[3,2]=l
    def reduction(g):
        H=g[2:,2:]; B=g[:2,2:]
        return H.det(),H.det()*g[:2,:2]-B*H.adjugate()*B.T
    d,R=reduction(K); D,T=reduction(S.T*K*S)
    same('flow volume',sp.expand(d-D),0)
    same('flow horizontal minors',(T-R).applyfunc(sp.expand),sp.zeros(2))
    P,Q=sp.Integer(5),sp.Integer(9); a,b=sp.Rational(5,4),sp.Rational(13,12)
    same('flow example mass',(P+Q*(a*a+b*b-1))/2,sp.Rational(165,16))
    same('flow example J',6*sp.sqrt(P+Q+1)*a*b,65*sp.sqrt(15)/8)
running(); star(); grs(); flow()
print('PASS')
