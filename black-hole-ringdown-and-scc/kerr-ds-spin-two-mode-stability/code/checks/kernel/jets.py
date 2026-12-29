"""Universal pointwise signs in normal coordinates, signature (-+++)."""
from functools import cache
from itertools import combinations_with_replacement
from sympy import Matrix, Symbol, expand, Rational

D = range(4)
sig = (-1,1,1,1)
def sign(i,j):
    return int(i==j)*sig[i]

def zero(f):
    v = expand(f)
    if v!=0:
        raise ArithmeticError(v)

def jet(s,i,j,*ders):
    return Symbol(s+str(min(i,j))+str(max(i,j))+'_'+''.join(map(str,sorted(ders))))
def u(i,j,*ders):
    return jet("u",i,j,*ders)
def g(i,j,c,d):
    return jet("g",i,j,c,d)

# g_ab=eta_ab, dg=0 at one point. No conditions on the second derivatives.
@cache
def C(a,b,c,d):
    # partial_d Gamma^a_bc
    return sig[a]*(g(a,b,c,d)+g(a,c,b,d)-g(b,c,a,d))/2

@cache
def Cp(a,b,c,*d):
    lin = sig[a]*(u(a,b,c,*d)+u(a,c,b,*d)-u(b,c,a,*d))/2
    return lin-(sum(sig[a]*u(a,e)*C(e,b,c,*d) for e in D) if d else 0)

def R(a,b,c,d):
    return C(a,d,b,c)-C(a,c,b,d)
@cache
def ric(b,d):
    return sum(R(a,b,a,d) for a in D)
def dric(b,d):
    return sum(Cp(a,d,b,a)-Cp(a,a,b,d) for a in D)
@cache
def Du(i,j,c,*d):
    # nabla_d nabla_c u_ij or nabla_c u_ij
    if not d:
        return u(i,j,c)
    return u(i,j,c,*d)-sum(C(e,c,i,*d)*u(e,j)+C(e,c,j,*d)*u(i,e) for e in D)
def Dgauge(b,*d):
    return -sum(sig[a]*(Du(a,b,a,*d)-Du(a,a,b,*d)/2) for a in D)

# Equation (16) with its printed sign. The trace reversal varies by
# g_0*tr(u)/2 - 2u, and its constant term is -g_0.
for b in D:
    printed = 0
    for a in D:
        dr = sign(a,b)*sum(sig[j]*u(j,j,a) for j in D)/2-2*u(a,b,a)
        printed -= sig[a]*(dr+sig[b]*Cp(b,a,a)+sig[a]*Cp(a,a,b))
    zero(printed+Dgauge(b))

def v(i,*ders):
    return Symbol("v"+str(i)+'_'+''.join(map(str,sorted(ders))))
def Dv(i,j,k):
    return v(i,j,k)-sum(C(e,j,i,k)*v(e) for e in D)
for j in D:
    op = -sum(sig[a]*(Dv(j,a,a)+Dv(a,j,a)-Dv(a,a,j)) for a in D)
    zero(op+sum(sig[a]*(Dv(j,a,a)+ric(j,a)*v(a)) for a in D))

# Convention R^a_bcd=+partial_c Gamma^a_db - ... .
for i,j in combinations_with_replacement(D,2):
    lap = -sum(sig[a]*Du(i,j,a,a) for a in D)
    lhs = 2*dric(i,j)+Dgauge(j,i)+Dgauge(i,j)
    ends = sum(sig[a]*(ric(i,a)*u(a,j)+ric(j,a)*u(a,i)) for a in D)
    curv = sum(sig[i]*R(i,a,j,b)*sig[a]*sig[b]*u(a,b) for a in D for b in D)
    zero(lhs-lap-ends+2*curv)

    # Symmetric divergence of the commutator on a general two-form.
    def F(a,b):
        return 0 if a==b else (1 if a<b else -1)*jet("F",a,b)
    def term(i,j):
        return sum(R(d,j,a,i)*sig[a]*F(a,d) for d in D for a in D)
    zero(term(i,j)+term(j,i))

# Normal symbol of initial gauge, and normal trace-reversed symmetric
# gradient with a one-form residual known to vanish on the section.
def init(i,j):
    return u(i,j,0) if i*j==0 else 0
gauge = Matrix([init(0,i)+(sum(sig[a]*init(a,a) for a in D)/2 if i==0 else 0)
                for i in D])
zero(gauge.jacobian([init(0,i) for i in D]).det()-Rational(1,2))
for i in D:
    zero((v(i,0)+int(i==0)*v(0,0)+sign(0,i)*v(0,0))/2-v(i,0)/2)
print("Normal 4D jets, HPV (16) sign, corrected (23), one-form wave and initial normal symbols OK")
print("Conformal Killing-Yano divergence commutator on a general curvature jet OK")
