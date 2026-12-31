import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/-! Conditional inequalities. No statistical assumptions or source measurements
are inferred by these proofs. Frequencies and transfer ratios enter as hypotheses. -/
namespace Bounds
theorem window (r R B L I J : ℝ) (hi : 0 < I) (hj : 0 < J) :
    (r < R ∧ r * I < B ∧ r * J < L) ↔ r < min R (min (B / I) (L / J)) := by
  rw [lt_min_iff, lt_min_iff, lt_div_iff₀ hi, lt_div_iff₀ hj]

theorem belowCut (r R B L I : ℝ) (hi : 0 < I) (hl : 0 < L) :
    (r < R ∧ r * I < B ∧ r * 0 < L) ↔ r < min R (B / I) := by
  simp only [mul_zero, hl, and_true, lt_min_iff, lt_div_iff₀ hi]

-- Any one positive PTA response adds an exact lower bound.
theorem targetWindow (r p K U : ℝ) (hk : 0 < K) :
    (p ≤ r * K ∧ r < U) ↔ (p / K ≤ r ∧ r < U) := by
  rw [div_le_iff₀ hk]

theorem feasible (lo U : ℝ) :
    (∃ r, lo ≤ r ∧ r < U) ↔ lo < U := by
  constructor
  · rintro ⟨r, hr, hu⟩
    exact lt_of_le_of_lt hr hu
  · exact fun h => ⟨lo, le_rfl, h⟩

-- If a low-frequency target is reached, a lower bound on growth and on
-- relative transfer forces an inconsistent 25 Hz amplitude.
theorem blueNoGo (p g d : ℝ) (hp : 1 / 10^10 ≤ p) (hg : 900 ≤ g)
    (hd : 1/2 ≤ d) (hu : p * g * d < 13 / 10^10) : False := by
  have a : (1:ℝ)/10^10 * 900 ≤ p * g :=
    mul_le_mul hp hg (by norm_num) (by linarith)
  have b := mul_le_mul a hd (by norm_num : (0:ℝ) ≤ 1/2)
    (by linarith : 0 ≤ p * g)
  linarith

theorem lowTilt (r G : ℝ) (hr : r ≤ 36/1000) (hG : G ≤ 620000) (h0 : 0 ≤ G) :
    r * G * (21 / 10^10) * (11 / 10^7) < 1 / 10^10 := by
  have := mul_le_mul hr hG h0 (by norm_num : (0:ℝ) ≤ 36/1000)
  linarith

theorem radiationBudget (q a g gw : ℝ) (hg : 0 < g) (ha : 0 ≤ a) :
    (q * (1+a) * g + gw < 3/10) ↔ q < (3/10-gw)/((1+a)*g) := by
  rw [lt_div_iff₀ (by positivity : 0 < (1+a)*g), ← mul_assoc]
  constructor <;> intro h <;> linarith

-- Conditional MD-tail obstruction from the two marginal intervals.
-- The two alternatives are the low-tilt ratio and high-tilt edge-power bounds.
theorem mdPair (y1 y8 p : ℝ) (h1 : y1 ≤ 46/10^11) (h8 : 35/10^10 ≤ y8)
    (hp : p < 1) (split : y8 ≤ 15/2 * y1 ∨ y8 ≤ (3/10^9)*p) : False := by
  rcases split with h | h <;> linarith

-- TW action evaluated at the upper root. Multiplication avoids a pole.
theorem duration (t b : ℝ) (h : 932/1000 ≤ t) (u : t < 1)
    (hb : b*(1-t) = 160*(3*t-1)) : 4000 < b := by
  by_contra! h'
  have := mul_le_mul_of_nonneg_right h' (sub_nonneg.mpr (le_of_lt u))
  linarith

-- Sw and Se are bounded by one and have been absorbed into the factors x,y,
-- which also include the squared efficiencies and lifetime suppression.
theorem weakPeak (red x y b : ℝ) (hr : red ≤ 6) (hx : x ≤ 1/100)
    (hy : y ≤ 1/100) (xx : 0 ≤ x) (yy : 0 ≤ y) (hb : 4000 ≤ b) :
    (265/10^8) * (red*x) / b + (13/10^7) * (red*y) / b^2 < 4/10^11 := by
  have bx := mul_le_mul hr hx xx (by norm_num : (0:ℝ) ≤ 6)
  have by' := mul_le_mul hr hy yy (by norm_num : (0:ℝ) ≤ 6)
  have bp : 0 < b := by linarith
  have bs : (4000:ℝ)^2 ≤ b^2 := by nlinarith
  have p : (265/10^8) * (red*x) / b ≤ 3975/10^14 := by
    rw [div_le_iff₀ bp]
    linarith
  have q : (13/10^7) * (red*y) / b^2 ≤ 5/10^15 := by
    rw [div_le_iff₀ (by positivity)]
    linarith
  linarith

#print axioms targetWindow
#print axioms feasible
#print axioms window
#print axioms belowCut
#print axioms blueNoGo
#print axioms lowTilt
#print axioms radiationBudget
#print axioms mdPair
#print axioms duration
#print axioms weakPeak
end Bounds
