"""Small independent symbolic and combinatorial failure tests."""
from itertools import permutations
import sympy as s
def check():
    w,p,B,C,k,d,L,t=s.symbols('w p B C k d L t')
    D=(p+B)*(p+C)+4*w*p
    # Eliminate by matrix multiplication in (5)-(6)
    M=s.Matrix([[p+B,-2*p],[2*w,p+C]])
    rhs=s.Matrix([[t,1],[t,-w/4]])
    feed=2*d*s.Matrix([[-w,-w*p/4],[t*w,-t*p]])
    corr=feed*M.adjugate()*rhs
    h=-2*d*w*t*(3*p+C+p*(p+B-2*w)/4)
    T=-2*d*w*(C+p*(1-w)-p*w*(p+B)/16)
    V=2*d*t**2*(w*C+5*w*p-p*(p+B))
    assert s.expand(M.det()-D)==0
    assert (corr-s.Matrix([[h,T],[V,-h]])).applyfunc(s.expand)==s.zeros(2)
    assert s.rem(s.expand(T*V+h*h),D,p)==0
    theta=s.symbols('theta',real=True)
    weight=2*((-1+w*s.cos(theta))**2-(1-w)**2/2)
    coef=[s.trigsimp(s.integrate(weight*s.cos(n*theta),(theta,0,2*s.pi))/(2*s.pi)) for n in (1,2)]
    assert [s.simplify(c) for c in coef]==[-2*w,w**2/2]
    print('Independent Fourier feedback, Schur matrix and rank-one residue PASS')
    # Exterior cleared equation. The cubic coefficient of v-prime is essential.
    x,M,r,l=s.symbols('x M r l')
    v=s.Function('v')(r)
    f=1-2*M/r
    op=f*s.diff(f*(v.diff(r)-l*v/f),r)-l*(f*v.diff(r)-l*v)-(l*l+6*f*(r-M)/r**3)*v
    eq=r*r*(r-2*M)*v.diff(r,2)+2*r*(M-l*r*r)*v.diff(r)-6*(r-M)*v
    assert s.cancel(op*r**3/f-eq)==0
    assert s.expand(eq).coeff(v.diff(r)).coeff(r,3)==-2*l
    print('Exterior conjugated equation and cubic coefficient PASS')
if __name__=='__main__':check()
