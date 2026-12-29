"""Both future charts, both poles and reconstruction of the orbit shifts."""
import sympy as sp
from sympy import I, Matrix, diag, eye, symbols
from gr4 import norm

def zero(f):
    v = norm(f)
    if v!=0:
        raise ArithmeticError(v)

def check(A):
    for f in A:
        zero(f)

def wedge(u,v):
    return u*v.T-v*u.T

r,u,a,h,Q,f,s = symbols("r u a h Q f s")
A = r*r+a*a
X = 1+h*a*a
S = A-a*a*s
G = X-h*a*a*s
B = s*G
dt,dr,du,dphi = [eye(4)[:,i] for i in range(4)]
T = (dt-a*s*dphi)/X
Z = (dt-A/a*dphi)/X
Tw = T+S*f/Q*dr
g = S/Q*dr*dr.T + S/B*du*du.T + (a*a*B*Z*Z.T-Q*Tw*Tw.T)/S
reg = S*(1-f*f)/Q*dr*dr.T + S/B*du*du.T + (a*a*B*Z*Z.T-Q*T*T.T)/S-f*(dr*T.T+T*dr.T)
check(g-reg)
zero(reg.det(method='berkowitz')+S*S/X**4)
check(wedge(dr,Tw)-wedge(dr,T))
# Polar smoothness of the angular quadratic form. s = 1-u^2.
D = S/(G*(1-s))
C = G*A**2/(X**2*S)
zero((D-C).subs(s,0))
for pole in [-1,1]:
    # m applied to x + i*pole*y contributes the factor uG-pole*X.
    zero((u*G-pole*X).subs({u:pole,s:0}))
    zero(((u*G+pole*X)-2*pole*X).subs({u:pole,s:0}))

# Use f = +/- 1 + Q*t in the two simple-root neighborhoods.
t = symbols('t')
l = Matrix([X*A*(1-f)/Q,1,0,X*a*(1-f)/Q])
n = Matrix([X*A*(1+f),-Q,0,X*a*(1+f)])/(2*S)
m = Matrix([I*X*a*s,0,-B,I*X])
mb = m.xreplace({I:-I})
for sign in [-1,1]:
    boost = Q if sign==-1 else 1
    frame = Matrix.hstack(boost*l,n/boost,m,mb)
    pull = {f:sign+Q*t}
    chart = reg.subs(pull).applyfunc(norm)
    frame = frame.subs(pull).applyfunc(norm)
    for entry in list(chart)+list(frame):
        if entry.as_numer_denom()[1].subs(Q,0)==0:
            raise ArithmeticError("pole in horizon chart")
    # m here is missing the factor 1/(sqrt(2*B)*(r+i*a*u)).
    goal = Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,0,2*B*S],[0,0,2*B*S,0]])
    check(frame.T*chart*frame-goal)
    check(frame.subs(Q,0).T*chart.subs(Q,0)*frame.subs(Q,0)-goal)
print("Both simple-root charts, horizon frames before and on Q=0, both polar frame factors OK")

# Orbit reconstruction uses a reduced symmetric product.  Points with
# g(U,U)=0 or degenerate orbit Gram determinant are allowed.
d,e0,m0 = symbols('d e0 m0')
A0,B0,C0 = symbols('A0 B0 C0')
alpha,beta = Matrix(symbols("x:3")+(0,)), Matrix(symbols("y:3")+(0,))
U = Matrix([A0,B0,C0,e0])
V = Matrix([d,m0,0,1]) # g(V,V)=1 after normalization of its covector
K = alpha*U.T+U*alpha.T+beta*V.T+V*beta.T
Z = U-e0*V
reduced = K-K[:,3]*V.T-V*K[:,3].T
check(reduced-alpha*Z.T-Z*alpha.T)
print("Orbit reconstruction algebra for null as well as non-null orbit planes OK")
