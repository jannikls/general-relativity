"""Kerr near-horizon block and principal angular Einstein equation.
Independent of angular position in a local orthonormal dyad."""
import sympy as s
a,r,H,S,Delta=s.symbols('a r rplus sin2 Delta',real=True)
P=r*r+a*a; sig=P-a*a*S
# Kerr: Sigma ds^2_{t,phi} = -Delta(dt-a S dphi)^2 + S(P dphi-a dt)^2
om=a/(H**2+a**2)
norm=(-Delta*(1-a*S*om)**2+S*(P*om-a)**2)/sig
cross=(Delta*a*S*(1-a*S*om)+S*P*(P*om-a))/sig
radial=sig*Delta/P**2
for expr,order in [(norm+radial,2),(cross,1)]:
 # On the horizon P+=2r+. Substitute Delta=(r-H)(r-r-) only.
 v=s.cancel(expr.subs(Delta,(r-H)*(r-(2-H))))
 for i in range(order):assert s.cancel(s.diff(v,r,i).subs(r,H))==0
print('PASS corotating g_tt+g_xx=O(Delta^2), g_tA=O(Delta) for subextremal Kerr')
# Compute Ricci for ds^2=-2F du dv + h_AB dy^A dy^B at h=I
# (suppressed shifts and angular derivatives are lower order by power counting).
F,Fu,Fv=s.symbols('F Fu Fv')
X,Y,Z=[s.Matrix([[i,k],[k,j]]) for i,j,k in [s.symbols(q+'11 '+q+'22 '+q+'12') for q in 'XYZ']]
def mat(f,h):return s.diag(s.Matrix([[0,-f],[-f,0]]),h)
m=mat(F,s.eye(2));g=m.inv();zero=s.zeros(4)
d=[mat(Fu,X),mat(Fv,Y),zero,zero];ig=[-g*w*g for w in d]
def dd(i,j):return mat(0,Z) if {i,j}=={0,1} else zero
ii=range(4)
def C(k,i,j,e=None):
 q=g if e is None else ig[e]
 v=sum(q[k,l]*(d[i][l,j]+d[j][l,i]-d[l][i,j]) for l in ii)/2
 if e is not None:v+=sum(g[k,l]*(dd(i,e)[l,j]+dd(j,e)[l,i]-dd(l,e)[i,j]) for l in ii)/2
 return v
def R(i,j):
 return sum(C(k,i,j,k)-C(k,i,k,j)+sum(C(k,k,l)*C(l,i,j)-C(k,j,l)*C(l,i,k) for l in ii) for k in ii)
M=s.Matrix(2,2,lambda i,j:s.expand(F*R(i+2,j+2)))
assert (M-Z+(X*Y+Y*X)/2-(s.trace(X)*Y+s.trace(Y)*X)/4).applyfunc(s.expand)==s.zeros(2)
N=(M-Z).subs({X[1,1]:-X[0,0],Y[1,1]:-Y[0,0]})
assert (N-s.trace(N)*s.eye(2)/2).applyfunc(s.expand)==s.zeros(2)
print('PASS F*R_AB = Z - {X,Y}/2 + (tr(X)Y+tr(Y)X)/4, cancellation of both lapse gradients')
print('TF inputs quadratic term',N)
print('Traceful negative control',s.simplify((M-Z-s.trace(M-Z)*s.eye(2)/2)[0,1]))
assert s.simplify((M-Z-s.trace(M-Z)*s.eye(2)/2)[0,1])!=0
