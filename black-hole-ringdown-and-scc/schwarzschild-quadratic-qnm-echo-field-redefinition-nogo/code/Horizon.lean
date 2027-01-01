import Mathlib
namespace Horizon

theorem pole (x y : ℝ) :
    -(58/105)*(x*y) - 16/7*x^2*y + 16/7*x*y^2 - 32/105*x^3*y - 32/105*x*y^3
    + 332/35*x^2*y^2 + 48/35*x^3*y^2 - 48/35*x^2*y^3 - 64/105*x^3*y^3
    = -4*(x+1/4)*(y-1/4)*(8/105*x*y*(2*x*y-4*x+4*y-29)) := by ring

theorem subtractLocal (A B : ℝ → ℝ) (V S Q H : ℝ)
    (lin : ∀ a b, A (a+b) = A a + A b)
    (linB : ∀ a b, B (a+b) = B a + B b)
    (eq : -4 * A (B (H+Q)) - V*(H+Q) = S) :
    -4*A (B H)-V*H = S - (-4*A (B Q)-V*Q) := by
  rw [linB,lin] at eq
  linarith

theorem derivativeContact (q : ℝ → ℝ) (a b : ℝ) (h : ContDiff ℝ 1 q) :
    (∫ x in a..b, deriv q x) = q b - q a := by
  apply intervalIntegral.integral_eq_sub_of_hasDerivAt
  · intro x _
    exact (h.differentiable (by norm_num) x).hasDerivAt
  · exact (h.continuous_deriv (by norm_num)).intervalIntegrable _ _

theorem tortoise (r : ℝ) (h : 2 < r) :
    HasDerivAt (fun t : ℝ => t + 2 * Real.log (t/2 - 1)) (r/(r-2)) r := by
  have hn : r/2 - 1 ≠ 0 := by linarith
  have he : r - 2 ≠ 0 := by linarith
  have dh : HasDerivAt (fun t : ℝ => t/2 - 1) (1/2) r :=
    ((hasDerivAt_id' r).div_const 2).sub_const 1
  convert (hasDerivAt_id' r).add ((dh.log hn).const_mul 2) using 1
  field_simp
  ring

theorem finitePath (a b ε : ℝ) (r : ℝ → ℝ) (g : ℝ → ℝ)
    (hc : Continuous g) (ha : r a = 2*(1+ε)) (hb : r b = 3)
    (h : ∀ x ∈ Set.uIcc a b, HasDerivAt r (g x) x) (he : 0 < ε) :
    (∫ x in a..b, g x) = 1-2*ε ∧ (∫ x in a..b, g x) < 1 := by
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h (hc.intervalIntegrable a b),ha,hb]
  constructor <;> linarith

theorem normNoLinear (c K : ℝ) (h : ∀ L : ℝ, 0 < L → |c| * L ≤ K) : c = 0 := by
  by_contra hc
  have hp := abs_pos.mpr hc
  have ht := h ((|K|+1)/|c|) (div_pos (by positivity) hp)
  rw [mul_div_cancel₀ _ (ne_of_gt hp)] at ht
  linarith [le_abs_self K]

theorem wallFlux (w R : ℝ) (h : |R| ≤ 1) : (R*w)^2 ≤ w^2 := by
  obtain ⟨hl,hu⟩ := abs_le.mp h
  have hh : R^2 ≤ 1 := by nlinarith
  rw [mul_pow]
  exact mul_le_of_le_one_left (sq_nonneg w) hh

theorem control (a b : ℝ) : (∫ _ in a..b, (1:ℝ)) = b-a := by simp

theorem spin (Ω w z : ℝ) : (w+z)-4*Ω = (w-2*Ω)+(z-2*Ω) := by ring

theorem tracefree (a b c d : ℝ) :
    a*c+b*d+c*a+d*b = 2*(a*c+b*d) ∧
    a*d-b*c+c*b-d*a = 0 ∧
    b*c-a*d+d*a-c*b = 0 ∧
    b*d+a*c+d*b+c*a = 2*(a*c+b*d) := by
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

theorem echoDegree (k : ℕ) (h : k > 0) : 2*(k-1)<2*k ∧ k+(k-1)<2*k := by omega
theorem wallShift (h Q R p q : ℝ) :
    (h+p = R*(Q+q)) ↔ h = R*Q + (R*q-p) := by constructor <;> intro H <;> linarith

#print axioms pole
#print axioms subtractLocal
#print axioms derivativeContact
#print axioms tortoise
#print axioms finitePath
#print axioms normNoLinear
#print axioms wallFlux
#print axioms control
#print axioms spin
#print axioms tracefree
#print axioms echoDegree
#print axioms wallShift
end Horizon
