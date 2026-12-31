"""Generate three groups of four exact Lean polynomial certificates."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
from flint import fmpz_poly as P
print("""import Mathlib
namespace Sharp
set_option maxHeartbeats 5000000
set_option maxRecDepth 8192
noncomputable section
def B (n : ℕ) (t : ℝ) := 1-t^(n+2)
def D (n : ℕ) (t : ℝ) := 1-t^n
def A (n : ℕ) (t : ℝ) := B n t*D n t +
    (n+2:ℝ)*t^(n+2)*D n t-n*t^n*B n t
def L (n : ℕ) (t : ℝ) := (D n t)^2*(1-t^(n+1))
def C (n : ℕ) (t : ℝ) := (n+1:ℝ)*B n t*D n t*(1-t^(n+1))-(1+t^(n+1))*A n t
def Edge (n : ℕ) (t : ℝ) := (B n t)^(n+1)-(D n t)^(n+1)*(1+t^(n+1))^2
def Strict (n : ℕ) (t : ℝ) := (A n t)^2*(C n t)^(n-1)-(n:ℝ)^(n-1)*(L n t)^(n+1)
""")
def positive(p):
    # Replace -a t^j by a t^(j-1)(1-t) - a t^(j-1).
    c=list(map(int,p.coeffs()))
    terms=[]
    for j in reversed(range(1,len(c))):
        if c[j]<0:
            terms.append(f'{-c[j]}*t^{j-1}*(1-t)')
            c[j-1]+=c[j]
        if c[j]>0:terms.append(f'{c[j]}*t^{j}')
    assert c[0]>=0
    if c[0]:terms.append(str(c[0]))
    return '('+'+'.join(terms)+')'
t=P([0,1])
for n in (2,3,4):
 b=1-t**(n+2); d=1-t**n
 a=b*d-t*(b.derivative()*d-b*d.derivative())
 l=d**2*(1-t**(n+1))
 c=(n+1)*b*d*(1-t**(n+1))-(1+t**(n+1))*a
 for key,f in [('A',a),('C',c),('Edge',b**(n+1)-d**(n+1)*(1+t**(n+1))**2),
               ('Strict',a*a*c**(n-1)-n**(n-1)*l**(n+1))]:
    scalar,fac=f.factor()
    rhs=[]
    for p,j in fac:
        if p==t-1:
            rhs.append(f'(1-t)^{j}')
            scalar*=(-1)**j
        else:rhs.append(positive(p)+f'^{j}')
    assert scalar>0
    r='*'.join([str(scalar)]+rhs)
    print(f"""theorem {key}_D{n+3} {{t : ℝ}} (h : 0 < t) (u : t < 1) : 0 < {key} {n} t := by
  have ht := sub_pos.mpr u
  have eq : {key} {n} t = {r} := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity
""")
print("end\nend Sharp")
