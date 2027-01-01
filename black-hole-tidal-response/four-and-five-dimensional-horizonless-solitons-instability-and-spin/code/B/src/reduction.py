"""Exact reductions over Q. Powers are reduced only by the listed equations."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sympy as sp
from sympy import symbols, expand, rem, I, conjugate, groebner
def check(name,residual,*rules):
    f=expand(residual)
    count=len(sp.Add.make_args(f))
    for pol,x in rules:
        f=rem(f,pol,x)
    assert expand(f)==0,(name,str(f)[:300])
    print("PASS",name,"initial monomials",count)
def grs():
    P,Q,p,a,b,r,x=symbols('P Q p a b r x')
    d=p**2-1
    H=P+Q+1
    G=r*r-p*p*x*x+d
    A=G+2*P*(r+d+p*p*x)
    B=G+2*Q*(r+d-p*p*x)
    C2num=4*Q*(Q**2+d)*(r-1+(1+P)*(1-x))**2
    G0=G+2*(P-Q)*r+2*p*p*(P+Q)*x+2*d*(P-Q)+4*Q*(d-P)
    S,T=a-1,b-1 # a,b are cosh^2
    M=(P+Q*(1+S+T))/2
    D=p*(P-Q*(1+S+T))/2
    j2=d*P*Q*a*b
    W=A*B*a*b-A*G*(a*T+b*S)+G*G0*S*T
    m2=H*a*b
    U=(P+1)*S*b
    V=(P+1)*T*a
    Z=H*S*T
    # roots m+i*X+j*Y+i*j*Z0, i,j in {+1,-1}
    m,v,w,z=symbols("m v w z")
    roots=[m+i*v+j*w+i*j*z for i in [-1,1] for j in [-1,1]]
    from itertools import combinations
    from math import prod
    es=lambda k: sum(map(prod,combinations(roots,k)))
    check('Hadamard e1',es(1)-4*m)
    check('Hadamard e2',es(2)-6*m**2+2*(v**2+w**2+z**2))
    check('Hadamard e3',es(3)-4*m*(m**2-v**2-w**2-z**2)-8*v*w*z)
    check('Hadamard e4',es(4)-(m**2-v**2-w**2+z**2)**2+4*(m*z-v*w)**2)
    e2=6*m2-2*(U+V+Z)
    e4=(m2-U-V+Z)**2-4*(H-P-1)**2*a*b*S*T
    check('GRS M',m2-U-V-Z+2*(P+1)*S*T-(1+2*M))
    rule=(P*Q-d*H,P)
    check('GRS current',d**2*m2-j2,rule)
    check('GRS auxiliary function',(A*G-B*G0)*(P+Q)-C2num,rule)
    check('GRS dipole',D**2-M**2-d*(e4-e2+1)/4+j2,rule)
    check('GRS full AD',W-G*(G+4*M*r+4*D*p*x+d*(e2-2)+4*j2)+4*j2*(r-1)**2,rule)
def orbit():
    A,B,x,y,M,D,d,r,u=symbols('A B x y M D d r u', real=True)
    F=A+B
    G=r*r-u*u+d
    j=d*F/4
    U=x+I*A
    V=y+I*B
    z=(M-D+I*j)/2
    Z=z*conjugate(z)
    X=G+2*M*r+2*D*u+d*(x+y)/2
    W=G*(G+4*M*r+4*D*u+d*(x+y+A*B)+4*j**2)-4*j**2*(r-1)**2
    Y=2*Z*(r-u)-d*U*conjugate(V)/8*(r+u)+d/2*(z*U+conjugate(z*V))
    rules=((D**2-M**2-d*(x*y-A*B)/4+j**2,D),(2*F*M-A*y-B*x,M))
    check('projected determinant SOS',Z*(X**2-W)-Y*conjugate(Y),*rules)
    check('phase reconstruction',conjugate(z)*(M+D-I*j)/2+d*U*V/16,*rules)
    check('universal twist factor',W*(r+1)-4*j**2*(1+d-u**2)*(r-1)-
          G*((r+1)*(G+4*M*r+4*D*u+d*(x+y+A*B))+8*j**2))
if __name__=='__main__':
    grs()
    orbit()
