"""Small single-process identities for the finite-spin continuation."""
import sys, os
sys.dont_write_bytecode=True
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
            'VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'

import sympy as S

def need(ok, what):
    if not ok:
        raise ArithmeticError(what)

def zero(expr):
    need(S.cancel(expr)==0,str(expr))

def rotation():
    v,eta,b,a,O=S.symbols("v eta alpha a O")
    B=(1-v*v)*(1+b*v*v)
    w=1-b+1/eta-b*eta
    d=v*v+eta
    H=1/eta-b*v*v
    D=d*H
    C=1-2*B/D
    L=1/eta+b*eta
    zero(D-B-w*v*v)
    zero(C*C+4*w*v*v*B/D**2-1)
    zero(B.diff(v)/2-2*B*v/d-(C*B.diff(v)/2-2*w*v*B/D-2*b*v*B/H))
    zero(-1+2*eta/d-(-v*B.diff(v)/D-C-2*b*v*v/H))
    zero(B-v*B.diff(v)/2-1-b*v**4)
    zero(eta/d-(1+b*v**4)/D+b*v*v/H)
    p=1+b-a*(1-v*v)*O
    zeta=1+b-a*(1+eta)*O
    R=(b*(1+b)+a*O*(1/eta-b))/L
    zero(p/D-zeta/(L*d)-R/H)
    zero((1+eta)*H-(1-v*v)*L-d*(1/eta-b))
    # Squared operator norm of the real frequency derivative, divided by a^2.
    zero((1-v*v)**2/B-4*(1+eta)*(1-v*v)/(L*d)
         +4*(1+eta)**2*D/(L*d)**2-(1-v*v)/(1+b*v*v)-4*(1+eta)*(1/eta-b)/L**2)
    print("PASS angular rotation, derivative scalar, azimuthal cancellation and frequency norm")

def hypergeometric():
    t,b,I,H=S.symbols("t b iota H")
    P=t*(1-t)
    n=b*(1-2*t)+I
    V=(n*n-n*P.diff(t))/(4*P)+n.diff(t)/2+H
    left=(1-b-I)/2
    right=(b-I)/2
    g=left/t-right/(1-t)
    C=S.Rational(3,2)-b-I
    AB=(S.Rational(1,2)-I)**2+H-b*b
    zero(2*P*g+P.diff(t)/2-C+(2-2*I)*t)
    zero(P*(g*g+g.diff(t))+P.diff(t)*g/2-V+AB)
    print("PASS rotating hypergeometric parameters with complex cotangent coefficient")

if __name__ == '__main__':
    rotation()
    hypergeometric()
