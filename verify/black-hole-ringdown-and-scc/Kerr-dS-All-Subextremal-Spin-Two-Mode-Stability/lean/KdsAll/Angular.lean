import Mathlib.Tactic

/-! The numerical lower bound in (8) and the two mode regimes. -/
namespace KdsAll.Charts
noncomputable section

def lower (m z α : ℝ) :=
  max m 2 * (max m 2 + 1)-1-2*m*z-4*min m 2*z/(max m 2 + 1)+(9/10*m^2-3)*α

theorem one_mode {r α : ℝ} (hr : 0 ≤ r) (hr' : r ≤ 1/2)
    (_ha : 0 ≤ α) (ha' : 2*α ≤ r) :
    2 < lower 1 r α ∧ 5 - 20*r/3 ≤ lower 1 r α := by
  norm_num [lower]
  constructor <;> linarith

theorem high_mode {m r α : ℝ} (hm : 2 ≤ m) (_hr : 0 ≤ r) (hr' : r ≤ 1/2)
    (ha : 0 ≤ α) : 5-40*r/3 ≤ lower m (m*r) α := by
  rw [lower, max_eq_left hm, min_eq_right hm]
  have mp : 0 < m := by linarith
  have apos : 0 ≤ (9/10*m^2-3)*α := mul_nonneg (by nlinarith) ha
  have eq : m*(m+1)-1-2*m*(m*r)-4*2*(m*r)/(m+1) - (5-40*r/3) =
      (m-2)*(m+3-2*r*(m+2)-8*r/(3*(m+1))) := by
    field_simp
    ring
  have e : 8*r/(3*(m+1)) ≤ 1 := by rw [div_le_iff₀ (by positivity)]; linarith
  have pos : 0 ≤ m+3-2*r*(m+2)-8*r/(3*(m+1)) := by nlinarith
  linarith only [eq, mul_nonneg (sub_nonneg.mpr hm) pos, apos]

end
end KdsAll.Charts
