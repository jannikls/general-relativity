"""Produce Lean obligations from the two-step equations using V=v/(r-s)."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
from sympy import symbols, factor,expand
s,b=symbols('s b')
def fmt(a):return '('+str(factor(a)).replace('**','^')+')'
print("""import Certificate
namespace Tides
noncomputable section
set_option maxHeartbeats 1500000
def fw (s b e : ℝ) := -(s+b)*e*(e-1)+(b+2*s)*e
def gw (s b e : ℝ) := s*b*e*(e-4)
def fv (s b e : ℝ) := -(s+b)*e*(e-1)-(3*b+2*s)*e-b
def gv (s b e : ℝ) := s*b*e^2
theorem unique_step (a b k c : ℝ) (hk : k≠0) (h : k*a+c=0) (j : k*b+c=0) : a=b := by
  apply mul_left_cancel₀ hk
  linarith
theorem index_step (l n : ℝ) (hp : 0<n) (hl : n<2*l+1) : n*(n-2*l-1) ≠ 0 :=
  ne_of_lt (mul_neg_of_pos_of_neg hp (by linarith))""")
for l in (2,3):
    L=l*(l+1)
    for grav in (True,False):
        w={-1:0,0:int(grav)}
        v={-1:0,0:int(not grav)}
        statements=[]
        bw,bv=('A','C') if grav else ('B','D')
        for n in range(1,2*l+2):
            e=l+2-n
            g=e-2
            idx=n*(n-2*l-1)
            sw=f"fw s b ({e})*{fmt(w[n-1])}+gw s b ({e+1})*{fmt(w[n-2])}-{fmt(v[n-1])}"
            sv=f"fv s b ({g})*{fmt(v[n-1])}+gv s b ({g+1})*{fmt(v[n-2])}-{3*L}*s*b*{fmt(w[n-1])}"
            if idx:
                w[n]=factor(-((-(s+b)*e*(e-1)+(b+2*s)*e)*w[n-1]+s*b*(e+1)*(e-3)*w[n-2]-v[n-1])/idx)
                v[n]=factor(-((-(s+b)*g*(g-1)-(3*b+2*s)*g-b)*v[n-1]+s*b*(g+1)**2*v[n-2]-3*L*s*b*w[n-1])/idx)
                p,q=f"({idx})*{fmt(w[n])}",f"({idx})*{fmt(v[n])}"
            else:
                p,q=f"(-{2*l+1})*{bw}{l} s b",f"(-{2*l+1})*{bv}{l} s b"
            statements.extend([p+'+'+sw+'=0',q+'+'+sv+'=0'])
        print(f"theorem jet_{l}_{'grav' if grav else 'em'} (s b : ℝ) :")
        print('    '+' ∧\n    '.join(statements)+' := by')
        print(f"  unfold fw gw fv gv {bw}{l} {bv}{l}")
        print("  repeat' first | constructor | ring")
print("end\nend Tides")

