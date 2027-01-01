"""Cross-multiply every independent coefficient against the read-only comparison run."""
import pickle,json,sympy as sy
r=sy.Symbol('r')
def poly(a):return sum(c*r**k for k,c in enumerate(a))
out=json.load(open('data/coeff.json'))
S=pickle.load(open('scratch/S.pkl','rb'))
T,Q=pickle.load(open('scratch/Schi.pkl','rb'))
for name,ref in [('raw',S),('regular',T),('Q',Q)]:
 obj=out[name];assert len(obj)==len(ref)
 for i,j,a,b in obj:
  key=tuple(sum(1 for z in [i,j] if (z if z>=0 else 7-z)==k) for k in range(15))
  assert sy.cancel(poly(a)-poly(b)*sy.sympify(ref[key]))==0
 print(name,len(obj),'exact matches')
x,y=sy.symbols('x y')
def residue(key):
 return sum(sy.cancel((r-2)*poly(a)/poly(b)).subs(r,2)*x**j*y**(-i) for i,j,a,b in out[key] if i<0<j)
R=residue('raw'); A=residue('Q')
assert sy.expand(R+4*(x+sy.Rational(1,4))*(y-sy.Rational(1,4))*A)==0
print('coefficient of inverse r-2',sy.factor(R),'Q residue',sy.factor(A))
assert sy.expand(R+4*(x+sy.Rational(1,4))*(y-sy.Rational(1,4))*(A+x*y))!=0
print('PASS shifted Q rejected')
