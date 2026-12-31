"""Nonaxisymmetric Damour projection. Use x=cos(theta), Y^phi=P'_c."""
import sympy as s
x=s.Symbol('x')
p=1-x*x
q=s.diag(1/p,p);inv=q.inv()
def strain(m,odd):
    P=3*p if m else s.legendre(2,x)
    v=inv*s.Matrix([P.diff(x),s.I*m*P])
    # choose X^phi=-P', signed H shear has opposite sign to the odd RW amplitude
    if odd:v=s.Matrix([-v[1]*p,v[0]/p])
    J=v.jacobian([x]).row_join(s.I*m*v)
    return (v[0]*q.diff(x)+J.T*q+q*J-s.trace(J)*q)/4
def solve(i,j,m,c):
    Y=s.legendre(c,x).diff(x)
    DY=s.Matrix([[0,0],[Y.diff(x),0]])
    def inner(A,B):return s.integrate(s.cancel(s.trace(inv*A*inv*B)),(x,-1,1))
    LY=lambda M,n:s.I*n*Y*M+DY.T*M+M*DY
    A=strain(m,i);B=strain(-m,j)
    den=inner(LY(q,0),LY(q,0))
    assert den==s.Rational(4*(c-1)*c*(c+1)*(c+2),2*c+1)
    return s.factor(-4*(-s.I*inner(A,LY(B,-m))+s.I*inner(B,LY(A,m)))/den)
for i,j,m,c in [(0,1,0,2),(0,1,0,4),(0,0,2,3),(1,1,2,3)]:
    z=solve(i,j,m,c)
    print(i,j,m,c,'B/(omega T_i conj(T_j))',z,'antipodal prediction',s.factor(2*(-1)**c*z/(c*(c+1))))
    assert z==({2:s.I*9/7,4:-s.I*3/35,3:s.Rational(108,25)}[c])
