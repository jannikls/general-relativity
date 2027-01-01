"""Independent monomial Galerkin equations for a small finite tau system."""
from sympy import Rational as Q,Matrix,zeros,sqrt,N
from math import factorial as fac
# Basis y^j on [0,1]. Project the *definite* double primitive using the
# Rodrigues moment. This uses neither the solver's recurrences nor its banded LU.
def moment(k,j):
    if j+2<k:return 0
    return Q(fac(j)*fac(j+2),fac(j+2-k)*fac(j+k+3))
def a(l):return Q((l+1)**2-4,(2*l+1)*(2*l+3))
def compute(s):
    A,B,C=[zeros(51,51) for _ in range(3)]
    def emit(target,l,j,i,p,v):
        if not v:return
        for k in range(2,19):target[(k-2)*3+i-2,j*3+l-2]+=v*moment(k,p)
    for l in range(2,5):
        for j in range(17):
            # Monomial residual coefficients at degrees j-1,...,j+2
            for i,b in enumerate([2*j,8,-14*j-30,8*j+12]):emit(B,l,j,l,j-1+i,b)
            for i,c in enumerate([j*(j-1)+6*j+4-l*(l+1)+2,-2*j*(j-1)-10*j-6,j*(j-1)+4*j+2]):emit(C,l,j,l,j+i,c)
            for i,x in enumerate([-15-a(l)-a(l-1),-24,16]):emit(A,l,j,l,j+i,x)
            # Physical components scale as (1,alpha_2,alpha_2 alpha_3)
            if l<4:emit(B,l,j,l+1,j,-4)
            if l>2:emit(B,l,j,l-1,j,4*a(l-1))
            if l==2:emit(A,l,j,4,j,1)
            if l==4:emit(A,l,j,2,j,a(2)*a(3))
    f=zeros(51,1);f[18]=3;f[21]=-2
    P=A*s*s+B*s+C
    rhs=(s*A+B)*f
    sol=P.inv(method='DM')*rhs
    if P*sol!=rhs:raise ArithmeticError('rational residual')
    val=Matrix([sum(sol[i::3])*scale for i,scale in enumerate([1,sqrt(a(2)),sqrt(a(2)*a(3))])])
    return list(val)+list((Matrix([Q(13,2),2*sqrt(7)/35,0])-val)/s)
count=0
for line in open('transfers'):
    h,*vs=line.split()
    if h=='K':
        k,a0,a1=vs
        if abs(Q(a0))>Q('1e-52') or abs(1-Q(a1))>Q('1e-52'):raise ArithmeticError(line)
        print('Stehfest',k,'constant and DC sum rules within 1e-52')
    else:
        vals=compute(Q(1,int(h)))
        if len(vs)!=6:raise ArithmeticError('dimension')
        errors=[abs(N(Q(y)/t-1,125)) for y,t in zip(vs,vals)]
        print('N 16 m 3 s=1/'+h,'relative discrepancy max',N(max(errors),6))
        if max(errors)>Q('1e-90'):raise ArithmeticError(errors)
        count+=len(errors)
if count!=18:raise ArithmeticError('missing transfers')
print('TRANSFER PASS')
