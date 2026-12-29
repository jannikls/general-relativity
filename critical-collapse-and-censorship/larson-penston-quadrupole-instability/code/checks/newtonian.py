"""Exact check that the Newtonian lift is invertible off the sound surface."""
from sympy import symbols, expand, cancel, factor, Matrix
def run():
    X,y,d,n,s=symbols('X y d n s')
    f,p,o,r,t=symbols('f p o r t')
    V=y-X
    u=y*(n-2)
    j=n-y*u
    Ey=X+u
    En=(d-j-2*y*Ey*(2-n))/(1-y*y)
    # Continuity and Euler, with f=-2 Phi, r and t radial and transverse velocities
    a=-s*X*o-(2-n)*r+6*t
    b=p/2-(s*X+u)*r
    rhs={X:X,y:Ey,n:En,d:d*(2-n),f:p,p:6*f-p-2*d*o,
         r:(y*b-a)/(y*y-1),o:(y*a-b)/(y*y-1),t:(f/2-o-(s*X+V)*t)/y}
    def E(expr):return sum(expr.diff(i)*v for i,v in rhs.items())
    T=s*X*f+y*p
    P=(2*d*r-E(T)+T+(u-2*V)*p)/3
    P1=4*d*t-2*u*f-2*T
    M=-s*X*P-y*P1-2*n*f-2*u*P
    C=(s*X*T+y*E(T)+3*V*T-E(p)+p-M-(n+2)*p-(4*j-2*V**2-6)*f+2*(V-u)*P)/2
    wave=-2*(2*d-6*j-2*V*(u-V))*f+4*C+4*(u-V)*T+2*M-2*(-2*(u-V)+E(u)-u)*P
    for term in (E(j)-d+j,E(P)-P1,E(C)-M,E(M)-M+2*(u-V)*P1-wave):
        eq=cancel(term).subs(d,j*X/y)
        if cancel(eq)!=0:raise ValueError(factor(eq))
    det=factor(Matrix([f,p,C,M,P]).jacobian([f,p,o,r,t]).det())
    print('Newtonian inverse determinant',det)
    if cancel(det-8*d**3*y*(1-y*y)/3)!=0:raise ValueError('rank')
    print('PASS isothermal fluid-to-metric lift, spatial derivative identities and wave equation')
if __name__=='__main__':run()
