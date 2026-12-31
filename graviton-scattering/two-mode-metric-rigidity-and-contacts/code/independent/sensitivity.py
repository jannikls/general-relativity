"""Fresh, exact coefficient tests for the grid and for some putative loopholes."""
import sympy as s
import itertools as it,json
from pathlib import Path
X=s.sqrt(2);Y=s.sqrt(3);z=s.sqrt(5)/7
J=s.Matrix([[0,-1],[1,0]])
grid=0
for i,j,k in it.product(range(-3,4),repeat=3):
    a,b,c=s.Rational(i,7),s.Rational(j,11),s.Rational(k,13)
    M=s.Matrix([[a,b/2],[b/2,c]])
    assert s.expand((X*s.eye(2)+2*s.I*z*J+Y*M).det()-(X**2-4*z*z+X*Y*M.trace()+Y*Y*M.det()))==0
    assert (M.trace()**2+16*M.det()**2==0)==(i==j==k==0)
    grid+=1
print(grid,'exact rotating grid tests and trace/determinant zero equivalence')
# Trace-free Ricci block on diagonalizable complexified curvature.
d=range(4);pairs=list(it.combinations(d,2));a,b,c,x,y=s.symbols('a b c x y')
diag=[a,b,c,-a-b-c]
e=[x,y,-x-y,-x-y,y,x]
assert all(sum(e[k] for k,p in enumerate(pairs) if i in p)==0 for i in d)
# Any trace-free diagonal contraction of C or *C has this form in an orthogonal frame.
phi=[(diag[i]+diag[j])/2 for i,j in pairs]
css=2*sum(w*diag[i]*diag[j] for w,(i,j) in zip(e,pairs))
assert s.expand(css-4*sum(w*f*f for w,f in zip(e,phi)))==0
print('4 tr(W Phi^2) = W.S.S for a generic diagonalized S, W=C or dual')
# Expose the pure time kernel and quantify the effect of only the final timelike grid.
data=json.load(open('logs/matrices.json'))
m=s.Matrix(data['twelve']).applyfunc(s.sympify)
r=s.Matrix([[int(i in (4,6)) for i in range(19)]])
v=s.Matrix([[1,0,0,-1,s.Rational(1,48),0,-s.Rational(1,48)],
            [0,1,1,0,0,s.Rational(1,24),0]])
joined=m.col_join(r)
sol=joined[:,7:].gauss_jordan_solve(-(joined[:,:7]*v.T))[0]
sol=sol.subs({x:0 for x in sol.free_symbols})
print('pure time + rotation, two completions as columns',sol)
assert joined*v.T.col_join(sol)==s.zeros(joined.rows,2)
Q=s.Matrix(data['quotient']).applyfunc(s.sympify)
A=Q.applyfunc(s.re);B=Q.applyfunc(s.im)
print('stacked quotient real rank',A.rank(),'imaginary rank',B.rank())
assert A.rank()==10 and A[:,4]==s.zeros(A.rows,1)
assert A[:,7:].rank()==4
assert (A[:,:7]*v.T).row_join(A[:,7:]).rank()==6
for k in range(9):
    raw=A[8*k:8*k+8,:]
    print('n',s.Rational(k-4,5),'real block rank',raw.rank(),'cumulative',A[:8*k+8,:].rank())
print('both projected directions independent even modulo the four mixed columns')
# Direct exact check of the weight-ten pure same-helicity gradient polynomial.
s0,t=s.symbols('s t')
u=-s0-t
assert s.expand(s0**5+t**5+u**5-5*s0*t*u*(s0*s0+s0*t+t*t))==0
print('pure four-point derivative factor = 5 s t u (s^2+s t+t^2)')
# Two derivatives in the EOM can be redundant for the perturbative on-shell amplitude
# while changing the finite polynomial and hence the analytic data count.
a,X=s.symbols('a X')
assert s.expand((1+a*X)*X*(1+a*X)-X-2*a*X**2-a*a*X**3)==0
print('formal scalar unit test, exact extra double root',s.factor(X*(1+a*X)**2))
print('PASS')
