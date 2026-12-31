import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

noncomputable section
namespace Axiverse
open Real

def regge (x : ℝ) : ℝ := 4*x/(1+4*x^2)
def horizon (a : ℝ) : ℝ := a/(2*(1+√(1-a^2)))

theorem regge_increasing {x y : ℝ} (hx : 0 ≤ x) (hxy : x < y) (hy : y ≤ 1/2) :
    regge x < regge y := by
  have ha : 0 < 1+4*x^2 := by positivity
  have hb : 0 < 1+4*y^2 := by positivity
  have hc : 0 < 1-4*x*y := by nlinarith
  unfold regge
  apply (div_lt_div_iff₀ ha hb).2
  nlinarith [mul_pos (sub_pos.mpr hxy) hc]

theorem regge_inverse {a : ℝ} (ha : 0 ≤ a) (hu : a ≤ 1) :
    regge (horizon a) = a := by
  have he := Real.sq_sqrt (show 0 ≤ 1-a^2 by nlinarith)
  have hp : 0 < 1 + √(1-a^2) := by positivity
  unfold regge horizon
  field_simp
  nlinarith [congrArg (fun z : ℝ => a*z) he]

theorem regge_test {a x : ℝ} (ha : 0 ≤ a) (hu : a ≤ 1)
    (hx : 0 ≤ x) (hb : x ≤ 1/2) : x < horizon a ↔ regge x < a := by
  have hl : 0 ≤ horizon a := by unfold horizon; positivity
  have hh : horizon a ≤ 1/2 := by
    unfold horizon
    apply (div_le_iff₀ (by positivity)).2
    linarith [Real.sqrt_nonneg (1-a^2)]
  constructor
  · intro h
    simpa [regge_inverse ha hu] using regge_increasing hx h hh
  · intro h
    rcases lt_trichotomy x (horizon a) with hlt | he | hgt
    · exact hlt
    · rw [he, regge_inverse ha hu] at h
      exact False.elim (lt_irrefl _ h)
    · have h' := regge_increasing hl hgt hb
      rw [regge_inverse ha hu] at h'
      exact False.elim (lt_asymm h h')

-- w is dimensionless Im(M omega), G is the mass in time units, L = log N.
theorem occupation_test {w G T L : ℝ} (hw : 0 < w) (hT : 0 < T) :
    G*L/(2*w) < T ↔ G*L/(2*T) < w := by
  rw [div_lt_iff₀ (by positivity), div_lt_iff₀ (by positivity)]
  constructor <;> intro h <;> nlinarith

theorem slower_with_cycles {G w L cycles : ℝ}
    (hG : 0 < G) (hw : 0 < w) (hL : 0 ≤ L) (hc : 1 ≤ cycles) :
    G*L/(2*w) ≤ cycles*(G*L/(2*w)) := by
  exact le_mul_of_one_le_left (by positivity) hc

theorem box_test {w wlo G Ghi T Tlo L Lhi : ℝ}
    (hw : wlo ≤ w) (hg : 0 ≤ G) (hG : G ≤ Ghi)
    (ht : 0 < Tlo) (hT : Tlo ≤ T) (hl : 0 < L) (hL : L ≤ Lhi)
    (h : Ghi*Lhi < 2*wlo*Tlo) : G*L < 2*w*T := by
  have h1 := mul_le_mul hG hL hl.le (hg.trans hG)
  have h2 : 0 < wlo := by by_contra! hneg; nlinarith [mul_nonneg hg hl.le]
  exact lt_of_le_of_lt h1 (lt_of_lt_of_le h
    (mul_le_mul (by linarith) hT ht.le (by linarith)))

#print axioms regge_increasing
#print axioms regge_inverse
#print axioms regge_test
#print axioms occupation_test
#print axioms slower_with_cycles
#print axioms box_test
end Axiverse
