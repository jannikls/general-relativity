"""Polynomial differential intertwining, including both signs, at arbitrary x=cos(theta)."""
from sympy import QQ,ring
R,x,u,q,y=ring("x,u,q,y",QQ)
T=1-x*x
def drift(a,b,Y):
    # T times derivative of a*p + b*(Q*q_angular)
    k=(1+q)*Y
    return (T*(a.diff(x)+k*a)+(3+q*u+2*q*Y*x)*b,
            T*(b.diff(x)+(-u+2*Y*x)*a-k*b)+4*x*b)
def op(Y):
    # rows for (p_tilde/Q, q_tilde), so composition divided by Q^2
    a,b=T,R.zero
    # keep possible denominator T^j until the last step
    for j in range(3):
        c,d=drift(a,b,Y)
        f=2*j*x+(1-q)*Y*T
        a,b=c+f*a,d+f*b
    a,b=a.exquo(T**3),b.exquo(T**3)
    c,d=drift(a,b,Y)
    den=3+q*u-2*q*Y*x
    f=4*x+(1+q)*Y*T
    c,d=(c-f*a).exquo(den),(d-f*b).exquo(den)
    e,f=drift(c,d,Y)
    if e!=T*((-u-2*Y*x)*a-(1+q)*Y*c) or f!=T*((-u-2*Y*x)*b-(1+q)*Y*d):
        raise ArithmeticError("intertwiner")
    print("PASS both target equations as polynomial identities",Y,"degrees in x",*[v.degree(x) for v in (c,d,a,b)])
    return ((c,d),(a,b))
N=u**2*(q*u**2+3*u+2)**2-4*y**2*(3*q**2*u**4+12*q*u**3+(4*q**2+10)*u**2+(8*q-4)*u)+16*y**4*(3*q**2*u**2+6*q*u+(2*q-1)**2)-64*q**2*y**6
P,M=op(y),op(-y)
for A,B in [(P,M),(M,P)]:
    for i in range(2):
        for j in range(2):
            if sum(A[i][k]*B[k][j] for k in range(2)) != (N if i==j else 0):
                raise ArithmeticError("square")
    print("PASS four entries of composition N/Q^2")
