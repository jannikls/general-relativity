"""Independent coefficient audit around the integrating factor. Each f,g,k,h
and its theta derivative is a free symbol. Use d=sqrt(Delta), Dp=Delta'."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import socket,sympy
from sympy import symbols, I, Matrix, Rational as R, eye, cancel, zeros, diag
print("symbolic",sympy.__version__)
def check(a):
    for entry in a:
        assert cancel(entry)==0,entry
d,dp,H,G,cot,M,Q,rho,pc,aS=symbols('d Dp K Qhat cot M Q rho pc aS')
f,g,k,h,ft,gt,kt,ht=symbols('f g k h ft gt kt ht')
F0=3*(M-Q**2/rho)
F1=Q**2*pc/rho**2
U=rho/pc**2
A=Matrix([[0,-I*Q*pc/rho**2],[I*Q*U,0]])
for e in [-1,1]:
    # Negative spin uses (psi_-2,-psi_-1,-n,ell).
    L2=e*G+2*cot-3*I*aS/pc
    L1=-e*G-cot+3*I*aS/pc
    D0=e*I*H/d**2-R(1-e,2)*dp/d**2+3/pc
    D2=-e*I*H/d**2+(1+e)*dp/d**2-3/pc
    fr=(2*h*(F0-F1)-gt-L1*g)/d**(1+e)-D2*f
    gr=(ft+L2*f+2*k*(F0+F1))/d**(1-e)-D0*g
    kr=(2*U*g-ht-L2*h)/d**(1+e)-D2*k
    hr=(U*f+kt+L1*k)/d**(1-e)-D0*h
    b=-e*G-R(3,2)*cot+3*I*aS/pc
    B=I*Matrix([[b,F0/Q],[3*Q*U,-b]])
    c=d*(e*I*H/d**2+3/pc-3*dp/(4*d**2))
    for sign in (-1,1):
        def mix(F,W,K,Y):
            return Matrix([F+I*sign*d**(-e)*W,-2*Q*(K+I*sign*d**(-e)*Y)])
        Y=mix(f,g,k,h)
        Yr=mix(fr,gr-e*dp*g/(2*d**2),kr,hr-e*dp*h/(2*d**2))+(R(1,4)+e)*dp*Y/d**2
        Yt=mix(ft,gt,kt,ht)+cot*Y/2
        check(d*Yr-sign*I*Yt-sign*A*Y-(c*eye(2)-sign*B)*mix(f,-g,k,-h))
        print("PASS (1),(3) -> (4) spin",e,"chirality",sign)
# Constant blocks in (8) and the i eigenspace of IJ.
t0,t1,L,R0,Rfirst=symbols('theta0 theta1 lambda R0 Rfirst')
theta=Matrix([[t0,t1],[t1,-t0]])
J=Matrix([[0,-1],[1,0]])
S=diag(J,-J)
D=diag(I,I,-I,-I)
def off(x,y): return zeros(2).row_join(x).col_join(y.row_join(zeros(2)))
I4=off(eye(2),eye(2))
J4=off(-J,J)
A0=off(I*theta,-I*theta)
for H4 in (I4,J4):
    for op in (D,A0): check(op*H4+H4*op)
check(I4*J4-S)
P,T=symbols("P T")
def lift(P,T):
    x=(P+I*T)/2
    y=(-P+I*T)/2
    return Matrix([x,-I*x,y,I*y])
V=lift(P,T)
check(S*V-I*V)
Vp=lift(t0*P+(L+t1)*T,(t1-L)*P-t0*T)
check(D*Vp+A0*V-L*V)
pair=(V+I4*V).row_join(-I*(V-I4*V))
rad=Matrix([[R0,Rfirst-I*L],[Rfirst+I*L,-R0]])
check((R0*I4+Rfirst*J4)*pair+(L*(V-I4*V)).row_join(-I*L*(V+I4*V))-pair*rad)
print("PASS (8) anticommutation, joint eigenspace, (10),(11)")
# Remove sin^(3/2), sin^(5/2). theta derivatives equal -sin times u derivatives.
u,s,z,m,C,b,beta=symbols("u s z m C b beta")
for e in (1,-1):
    j=e*((1+beta)*z-m/s**2)
    T0=3*u/(2*s)-s*j
    T1=-C-e*b*z*u
    pu=j*P+(-T1-L)*T
    qu=(L-T1)*P/s**2+(4*u/s**2-j)*T
    check([3*u*P/(2*s)-s*pu-T0*P-(L+T1)*s*T,
           5*u*T/2-s*s*qu-(T1-L)*P+T0*s*T])
# (11) -> (14),(15): logarithmic derivatives of the row factors.
Ke=symbols('Ke')
for e in (1,-1):
    D1=R(3,4)*dp-e*I*Ke
    # w uses z2 for +, z1 for -. w# uses the opposite row.
    J0=e*R(3,4)*dp-I*Ke
    J1=(e*R(3,4)-R(1,2))*dp-I*Ke
    check([J0-e*D1,J1+e*D1+R(1-3*e,2)*dp+2*I*Ke])
print("PASS sin rescaling to (p,q) for both signs; radial logarithmic derivatives (14),(15)")
