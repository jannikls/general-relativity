import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Conjugate exterior variables to the polar-areal system."""
import sympy as S
q,y,a,d=S.symbols('q y a d')
g=1+q
z=y*y
F=(1+q*a)/g
n=(2*F-g*d/(z*(1-a)))/(z-1)
N=z*n
m=N-2*F
L=1-a+m-q*N
H=(1+q*a)/(1-a)
Z=1+q*(2*d*H-z*a*a)
da=m-a*L-q*a*a*N
dd=d*(2-(g+2*q*a)*N)
def D(f):return y*L*f.diff(y)+da*f.diff(a)+dd*f.diff(d)
def check(name,v):
    assert S.cancel(S.together(v))==0,name
    print('PASS',name,flush=True)
X=y*(1-a)/(1-q*y*y*a)
V=y*a
C=d/Z
G=1/(1-q*V**2)
b2=G*Z
j=1+q*V*X
M=C*G*(1+q*q*V*V+g*V/X)
A=q*b2*(M+q*C*G*(1+V**2))
B=-q*b2*C*g*V*G/X
check('mass',b2*(1-2*q*M)-1)
check('radial metric',D(b2)-2*b2*B*j)
check('radius',D(X)-X*(1+B-A)*j)
check('density',D(C)/C-2+g*N)
check('energy',(X+V)*D(C)/C+g*j*G*D(V)+j*(2*q*V+g*(X*B+V*A)))
check('force',(X+V)*G*D(V)+j*(D(C)/C-2)/g+j*(A/q+V*X*B))
