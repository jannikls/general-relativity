"""Generate identities in real arithmetic directly from the independent coefficient arrays."""
import sympy as s,json
data=json.load(open('data/coeff.json'))
r=s.Symbol('r')
def pol(x):return sum(c*r**k for k,c in enumerate(x))
def read(key):return {(i,j):pol(a)/pol(b) for i,j,a,b in data[key]}
def fmt(p):return str(p).replace('**','^')
def rat(p):
 a,b=s.fraction(s.cancel(p))
 return '('+fmt(s.expand(a))+') / ('+fmt(s.factor(b))+')'
raw,Q,L,reg=map(read,['raw','Q','LQ','regular'])
f=(r-2)/r;dx=lambda a:s.cancel(f*s.diff(a,r))
def pot(n):return 2*f*(n*n*(n+1)*r**3+3*n*n*r**2+9*n*r+9)/(r**3*(n*r+3)**2)
vs=pot(2);Z=pot(9)
X=s.symbols('w3 w2 w1 p u1 u2 u3'); V,D,E,T=s.symbols('V D E T')
def jet(i):
 a=X[3+i]
 if not i:return (a,X[4],X[2],-V*a/4)
 sign=1 if i>0 else -1
 nxt=X[3+i+sign]
 b=[-V*X[3]/4,(-V*X[3+sign]+sign*D*X[3]/2)/4,(-V*a+sign*D*X[3+sign]-E*X[3]/4)/4]
 k=abs(i)
 return (a,nxt,b[k-1],b[k]) if i>0 else (a,b[k-1],nxt,b[k])
def name(i):return str(X[i+3])
def jname(i):return 'j'+name(i)
sub={V:vs,D:dx(vs),E:dx(dx(vs)),T:Z};lhs=[];expr=0;qr=[]
for k,((i,j),q) in enumerate(Q.items()):
 a,b,c=s.symbols('a%d b%d c%d'%(k,k,k));qr.extend([a,b,c])
 sub[a]=q;sub[b]=dx(q);sub[c]=dx(dx(q))
 h,u,v,d=jet(i);g,m,n,e=jet(j)
 expr+=(c-T*a)*h*g+2*b*(v*g+h*n-u*g-h*m)-4*a*(d*g+u*n+v*m+h*e)
 lhs.append(f'applyL T {a} {b} {c} {jname(i)} {jname(j)}')
coef={key:s.Poly(expr,*X).coeff_monomial(X[i+3]*X[j+3]) for key in raw for i,j in [key]}
head='''import Mathlib
set_option linter.unusedVariables false
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192
namespace Echo
'''
out=[head,'''structure Jet where
  val : ℝ
  du : ℝ
  dv : ℝ
  duv : ℝ

def product (a b : Jet) : Jet :=
  ⟨a.val*b.val, a.du*b.val+a.val*b.du, a.dv*b.val+a.val*b.dv,
    a.duv*b.val+a.du*b.dv+a.dv*b.du+a.val*b.duv⟩

noncomputable def applyL (T q qx qxx : ℝ) (a b : Jet) : ℝ :=
  let j := product ⟨q,-qx/2,qx/2,-qxx/4⟩ (product a b);
  -4*j.duv - T*j.val

theorem collect (w3 w2 w1 p u1 u2 u3 V D E T '''+' '.join(map(str,qr))+''' : ℝ) :''']
for i in range(-2,3):out.append('  let '+jname(i)+' : Jet := ⟨'+', '.join(fmt(x) for x in jet(i))+'⟩')
out.append('  '+' +\n  '.join(lhs)+' =\n  '+' +\n  '.join(f'({fmt(c)})*{name(i)}*{name(j)}' for (i,j),c in coef.items())+' := by\n  simp only [applyL, product]\n  ring\n#print axioms collect\n')
def pre(n):return f'theorem {n} (r : ℝ) (hr : 2 < r) :\n'
for k,c in coef.items():
 nm='cert_'+name(k[0])+'_'+name(k[1])
 # Expand only products of the formal jets. Substitution does not combine rational terms.
 assert s.cancel(c.subs(sub)-L[k])==0
 ex=fmt(c).replace('**','^')
 import re
 ex=re.sub(r'\b([abc][0-9]+|[VDET])\b',lambda m:'('+rat(sub[s.Symbol(m[0])])+')',ex)
 out.append(pre(nm)+'  '+rat(raw[k])+' - (\n    '+ex+') =\n    (r-2)*('+rat(reg[k]/(r-2))+') := by\n  have hp : 0 < r := by linarith\n  have hj : 0 < r - 2 := by linarith\n  field_simp\n  ring\n#print axioms '+nm+'\n')
out.append('end Echo')
open('Coefficients.lean','w').write('\n'.join(out)+'\n')
