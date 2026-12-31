"""Emit decimal bound proofs from a raw run. Lean checks the rationals."""
from pathlib import Path

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

src=Path('x86c.log').read_text().splitlines()
print("""import Roots
namespace Audit
open KNCone
noncomputable section
set_option maxHeartbeats 1500000
def back (s : ℝ) := s^2 / (1-s^2)
theorem back_pos {s : ℝ} (p : 0 < s) (h : s < 1) : 0 < back s := by
  unfold back; exact div_pos (sq_pos_of_pos p) (by nlinarith)
theorem back_inv {s : ℝ} (p : 0 < s) (h : s < 1) : slope (back s) = s := by
  have d : 0 < 1-s^2 := by nlinarith
  have a : 0 < 1+back s := by linarith [back_pos p h]
  have e : back s / (1 + back s) = s^2 := by
    apply (div_eq_iff a.ne').mpr
    unfold back; field_simp; ring
  unfold slope; rw [e,Real.sqrt_sq p.le]
theorem bracket {f : ℝ → ℝ} {l r y : ℝ} (p : 0 < l) (q : l < r) (s : r < 1)
    (hy : 0 < y) (z : f y = 0)
    (h : ∀ {i j : ℝ}, 0 < i → i < j → 0 ≤ f i → 0 < f j)
    (a : f (back l) < 0) (b : 0 < f (back r)) : l < slope y ∧ slope y < r := by
  have pl := back_pos p (q.trans s)
  have pr := back_pos (p.trans q) s
  have left : back l < y := by
    rcases lt_trichotomy (back l) y with u|u|u
    · exact u
    · rw [u,z] at a; exact (lt_irrefl _ a).elim
    · exact (not_lt.mpr a.le (h hy u z.ge)).elim
  have right : y < back r := by
    rcases lt_trichotomy y (back r) with u|u|u
    · exact u
    · rw [← u,z] at b; exact (lt_irrefl _ b).elim
    · exact ((ne_of_gt (h pr u b.le)) z).elim
  have lo := slope_strict pl left
  have hi := slope_strict hy right
  rw [back_inv p (q.trans s)] at lo
  rw [back_inv (p.trans q) s] at hi
  exact ⟨lo,hi⟩
""")
names=['back_pos','back_inv','bracket']
for name,t in [('pole','1'),('avg','0'),('equator','(-1/2)'),('neutrino',None)]:
    lo,hi=next(line.split()[3:5] for line in src if line.startswith('BRACKET '+name+' lambda '))
    require(int(hi)-int(lo)==1)
    pr='Root '+t if t else 'WeylRoot'
    mono='(fun hi hij h => Phi_mono (by norm_num) (by norm_num) hi hij h)' if t else '(fun hi hij h => Nu_mono hi hij h)'
    defs='Phi F0 F2' if t else 'Nu'
    names.append(name+'_lambda55')
    print(f'''theorem {names[-1]} {{y : ℝ}} (h : {pr} y) :
    {lo}/10^55 < slope y ∧ slope y < {hi}/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    {mono} ?_ ?_ <;> (unfold back {defs}; norm_num)''')
print('end\nend Audit')
for n in names:print('#print axioms Audit.'+n)
