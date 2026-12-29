import KdsAll.AngularIntegral
import KdsAll.Physical
import KdsAll.RightBentPhase

/-! Apply (8) and the bivariate charts in the physical frequency window.
All variables in the conclusion are the original geometric quantities. -/
namespace KdsAll.Charts
noncomputable section

set_option maxHeartbeats 1500000

theorem complete_square {C r : ℝ} (hc : 0 < C) :
    5-50/(9*C) ≤ 5-20*r/3+2*C*r^2 := by
  field_simp
  nlinarith only [sq_nonneg (3*C*r-5)]

theorem left_margin {m L r α C Y K : ℝ} (hm : m = 1 ∨ 2 ≤ m)
    (hr : 0 ≤ r) (hr' : r ≤ 1/2) (ha : 0 ≤ α) (ha' : 2*α ≤ r)
    (hL : lower m (m*r) α ≤ L) (hc : 0 < C)
    (hY : C*r^2 ≤ Y) (hK : 50/(9*C) < 5-K) :
    K < L+2*m^2*Y := by
  rcases hm with he|hm
  · subst m
    rw [one_mul] at hL
    have low := (one_mode hr hr' ha ha').2
    linarith only [hK, hL, low, complete_square (r:=r) hc, hY]
  · have low := high_mode hm hr hr' ha
    have pos := le_trans (show 0 ≤ C*r^2 by positivity) hY
    have sq : 4 ≤ m^2 := by nlinarith
    linarith only [hK, hL, low, complete_square (r:=2*r) hc, hY,
      mul_le_mul_of_nonneg_right sq pos]

open KdsAll.Geometry
variable {x c ω m L : ℝ}

theorem residue_product (w : Geometry.Window x c ω m) :
    2*n x c*m^2*(G x c (h x c) (X x c) (a x c) (a x c*ω/m) *
      f x c (h x c) (X x c) (W x c) (a x c) (a x c*ω/m)) ≤
    U x c ω m/(2*o x c ω m) := by
  have hn := w.toTriangle.n_pos
  have hm := w.prograde
  have hZ : 0 < Z x c := by linarith [w.toTriangle.Z_gt]
  have hQ := w.Q_pos
  have hAB : 0 < A x c ω m-B x c ω m := by linarith [w.A_pos, w.B_neg]
  rw [w.G_eq, w.f_eq]
  unfold U o
  field_simp
  have eq : Q x c ω m = (A x c ω m-B x c ω m)+δ x c*A x c ω m := by
    unfold Q Z
    ring
  rw [eq, ← w.residue_difference]
  have := w.toTriangle.δ_pos
  have := w.A_pos
  have := w.ξd_pos
  linarith only [show 0 ≤ δ x c*A x c ω m*(ξ x c (-Geometry.d x c) ω m)^2 by positivity]

/-- Equation (5), strictly, from the physical open window and the value (8).
The hypothesis on L permits an arbitrary normalized angular form vector. -/
theorem five (w : Geometry.Window x c ω m) (hm : m = 1 ∨ 2 ≤ m)
    (hL : lower m (m*(a x c*ω/m)) (α x c) ≤ L) :
    U x c ω m/(2*o x c ω m) + 2*Z x c <
      Right.V (U x c ω m) (n x c*L+Z x c+1) (o x c ω m) := by
  have t := w.toTriangle
  have b := w.frequency_bounds
  have h1 := left_margin hm w.chart.hr.le (b.2.2.1.trans b.2.2.2).le t.α_nn
    (b.1.trans b.2.1.le) hL w.chart.Cpos w.chart.event_Gf w.chart.event
  rw [t.J_eq, div_lt_iff₀ t.n_pos] at h1
  unfold Right.V
  have eq : U x c ω m / o x c ω m = 2*(U x c ω m/(2*o x c ω m)) := by ring
  linarith only [h1, w.o_bounds.2, residue_product w, eq]

theorem ClosedValue.physical (w : Geometry.Window x c ω m)
    (hL : ClosedValue m (a x c*ω) (α x c) L) :
    lower m (m*(a x c*ω/m)) (α x c) ≤ L := by
  have mp := w.prograde
  have h2 := w.frequency_bounds.2.2.1.trans w.frequency_bounds.2.2.2
  rw [mul_div_cancel₀ _ mp.ne']
  exact hL.eight w.toTriangle.α_nn (mul_pos (w.toTriangle.a_pos w.rotating) w.ω_pos).le
    (by linarith only [(div_lt_iff₀ mp).mp h2])

/-- Direct physical implication without assuming (8) as a numerical input. -/
theorem ClosedValue.five (w : Geometry.Window x c ω m) (hm : m = 1 ∨ 2 ≤ m)
    (hL : ClosedValue m (a x c*ω) (α x c) L) :
    U x c ω m/(2*o x c ω m) + 2*Z x c <
      Right.V (U x c ω m) (n x c*L+Z x c+1) (o x c ω m) :=
  Charts.five w hm (hL.physical w)

end
end KdsAll.Charts
