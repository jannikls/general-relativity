"""Exact angular, pencil, path, determinant and exceptional-row calculations."""
from pathlib import Path
import runpy
import sympy as S

def zero(expr):
    if S.cancel(expr) != 0:
        raise ArithmeticError(str(expr))

def synchronous(z):
    # Local jet, x inward, omega=m*Omega_i. The symbol v stands for i*s*m.
    x,d,r,K,Kp,O,V,B,Bp,C,v = S.symbols("x d r K Kp Omega V B Bp C v")
    D=x*(1-x)*(K+z*d*x*Kp)
    # V=-3*r/P+2*i*s*q*Z/(kP), left formal.
    diagonal=x*(D.diff(x)/(2*D)+v*O*x*(2*r+z*d*x)/D+z*d*V)
    upper=x*z*(B+z*d*x*Bp)/D
    lower=x*z*C
    M=S.Matrix([[diagonal,upper],[lower,-diagonal]]).applyfunc(S.cancel)
    residue=M.subs(x,0)
    b=z*B/K
    n0=S.Matrix([b,-1])
    left=S.Matrix([[1,b]])
    R=residue+S.eye(2)/2
    for expr in list(R*n0)+list(left*(S.eye(2)-R)):
        zero(expr)
    jet=M.diff(x).subs(x,0)
    defect=(left*jet*n0)[0]
    zero(z*K**2*defect/B-(B*C-2*K+2*z*d*Kp+4*v*O*r+2*z*d*K*V-z*d*K*Bp/B))
    # Negative controls for omission of the upper derivative and of the 1-x term.
    for bad in [defect.subs(Bp,0),defect+2*z*B/K]:
        if S.cancel(defect-bad)==0:
            raise ArithmeticError("undetected omission")
    mu,p,q=S.symbols("mu p q")
    mat=S.Matrix([[1-2*mu,-b],[0,1]])
    reduced=S.Matrix([p+b*q,(1-2*mu)*q])
    for expr in mat*reduced-(1-2*mu)*S.Matrix([p,q]):
        zero(expr)
    print("PASS exact synchronous row, regularized jet and two omitted-term controls",z)

for z in [1,-1]:
    synchronous(z)
u,t,l,g,m=S.symbols("u t lambda g m",real=True)
zero(S.re((t-u-l+S.I*m*g)*(-t-u-l-S.I*m*g))-((l+u)**2-t*t+m*m*g*g))
root=Path(__file__).resolve().parent
for src in ("angular_bounds.py","pencil.py","det_identity.py","exact_checks.py","spin.py"):
    runpy.run_path(str(root/src),run_name="__main__")

def angular():
    v,u=S.symbols("v u")
    P=1-v*v
    L=u+3*v/2
    Lp=-S.Rational(3,2)-L*v/P
    for k,c,sgn in [(1,-S.Rational(5,4),1),(2,S.Rational(7,4),-1)]:
        pot=((u+k*v)**2-S.Rational(1,4))/P+c
        zero(L**2/P+sgn*Lp-pot)
        for sa in (1,-1):
            for sb in (1,-1):
                A,B=sa*(u+k),sb*(u-k)
                d=-(A+S.Rational(1,2))/(2*(1-v))+(B+S.Rational(1,2))/(2*(1+v))
                zero(v-2*P*d-(A-B+(A+B+2)*v))
                zero(-P*(d**2+d.diff(v))+v*d+pot-((A+B+1)/2)**2+k**2-c)
                n=S.Symbol("n")
                ell=n+(A+B)/2
                zero(n*(n-1)+(A+B+2)*n+((A+B+1)/2)**2-k**2+c-(ell-1)*(ell+2))
    print("PASS both squared angular ladders, eight signed Jacobi reductions")

def endpoint():
    t,d,a,e,X,m=S.symbols("t delta a e Xi m")
    c=1+d
    R=1+d/2
    r=1+d*t
    A=lambda x: x*x+a*a
    O=lambda x: a*X/A(x)
    detune=lambda k: O(R)*(S.Rational(1,2)-k)*(1+d*k+R)/A(1+d*k)
    for k in (0,1):
        i=1+d*k
        other=1+d*(1-k)
        sig=m*detune(k)
        omega=m*O(R)+d*sig
        zero(omega-m*O(i))
        zero((a*a+e)*omega-a*X*m+m*O(i)*(i*i-e))
        zero(A(r)*sig+m*O(R)*(t-S.Rational(1,2))*(r+R)-m*O(i)*(t-k)*(r+i))
        zero(-A(other)*(sig-m*detune(1-k))-(2*k-1)*m*O(i)*(1+c))
    print("PASS endpoint detuning, frequency, radial numerator and signed drift")

def tilt():
    I=S.I
    X,Y,Z=S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-I],[I,0]]),S.diag(1,-1)
    tr,ti,ur,ui,wr,wi,gr,gi,fr,fi,cr,ci,L,j,b,w=S.symbols(
        "tr ti ur ui wr wi gr gi fr fi cr ci L j b w",real=True)
    for eps in (-1,1):
        for sign in (-1,1):
            n=-eps*b*X+sign*Y
            def bulk(coupling):
                A=(I*(tr+I*ti)+coupling*eps*j*(gr+I*gi))*X
                A+=(sign*L*(wr+I*wi)+ur+I*ui)*Y+(cr+I*ci+I*eps*j*(fr+I*fi))*Z
                return (n*A+A.H*n)/2-w*n
            M=bulk(-1)
            D=L*wr+sign*ur+eps*b*ti+b*j*gr
            V=ci+eps*j*fr
            B=tr+eps*(b*(L*wi+sign*ui)-j*gi)
            zero(M.trace()-2*D)
            zero(M.det()-D**2+(1+b*b)*(V*V+w*w)+B*B)
            bad=[bulk(1).trace()-2*D,M.det()-D**2+(1+b*b)*V*V+B*B]
            if any(S.expand(x)==0 for x in bad):
                raise ArithmeticError("undetected tilted current mutation")
    print("PASS four signed tilted currents, coupling-sign and drift controls")

def gains():
    t,g=S.symbols("j_minus_2 gain")
    R=S.Rational
    j=2+t
    p=R('.0201')
    cost=p*(R('1.25')+R('.35')*j)
    slope=p*R('.45')
    d=R('.081')+R('.17')*j
    e=R('2.839')+R('.86')*t+g
    r=S.expand(j*j+j-2+R('2.25')*(R('1.344')+g)**2-e*e)
    coeff=S.Poly(r,t).all_coeffs()
    if not (coeff[0]>0 and coeff[1].subs(g,0)>0 and coeff[1].subs(g,R('.04'))>0
            and min(S.Poly(coeff[2],g).all_coeffs())>0):
        raise ArithmeticError("reference gain")
    initial=((e-d)/(1+R('.0065'))-cost)/(1+slope)
    test=S.expand((1-slope)*initial-cost-R('.21')*p*j-R('2.27')-R('.65')*t-R('.90')*g)
    low=S.expand(((1-slope)*(R('2.016')+R('1.5')*g-R('.17')-cost)/(1+slope)
                  -cost-R('.21')*p-R('1.74')-g).subs(t,-1))
    if min(S.Poly(test,t,g).coeffs()+S.Poly(low,g).coeffs())<=0:
        raise ArithmeticError("propagation gain")
    print("PASS low and infinite-tail strengthened ellipse gain coefficients")

angular()
endpoint()
tilt()
gains()
