module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-! Conditional signed displacement of a finite-frequency crossing. -/
@[expose] public section
noncomputable section
namespace Rotscc

def shift (b₁ slope : ℝ) : ℝ := -b₁/slope

theorem shift_enclosure {b₁ slope : ℝ}
    (hb : 0.216118355597453647409313312926389471368160 ≤ b₁ ∧
          b₁ ≤ 0.216118355597453647409313312926389471368161)
    (hs : -0.711055585126860407460246192026037366905277 ≤ slope ∧
          slope ≤ -0.711055585126860407460246192026037366905276) :
    0 < b₁ ∧ slope < 0 ∧
    0.30394017024547479444723830505507695134217 < shift b₁ slope ∧
    shift b₁ slope < 0.30394017024547479444723830505507695134218 := by
  obtain ⟨hl,hu⟩ := hb
  obtain ⟨sl,su⟩ := hs
  have hn : slope < 0 := by linarith
  refine ⟨by linarith,hn,?_,?_⟩
  · rw [shift, lt_div_iff_of_neg hn]
    linarith
  · rw [shift, div_lt_iff_of_neg hn]
    linarith

theorem finite_shift_error {m k b₁ slope ε a p err : ℝ} (hm : 0 < m) (hs : slope < 0)
    (hr : b₁ * (2*k+1) / m + slope * (a-p) + err = 0)
    (he : m * |err| ≤ ε) :
    |m * (a-p) - shift b₁ slope * (2*k+1)| ≤ ε / (-slope) := by
  have hh : (m * (a-p) - shift b₁ slope * (2*k+1)) * (-slope) = m * err := by
    have hid : shift b₁ slope * slope = -b₁ := div_mul_cancel₀ _ hs.ne
    field_simp at hr
    linear_combination -hr + (2*k+1)*hid
  rw [le_div_iff₀ (neg_pos.mpr hs), ← abs_of_pos (neg_pos.mpr hs),
    ← abs_mul, hh, abs_mul, abs_of_pos hm]
  exact he

theorem finite_shift_right {m k b₁ slope ε a p err : ℝ}
    (hm : 0 < m) (hk : 0 ≤ k) (hb : 0 < b₁) (hs : slope < 0)
    (hr : b₁ * (2*k+1) / m + slope * (a-p) + err = 0)
    (he : m * |err| ≤ ε) (hε : ε < b₁) : p < a := by
  have hh := finite_shift_error hm hs hr he
  rw [le_div_iff₀ (neg_pos.mpr hs)] at hh
  have hl := (mul_le_mul_of_nonneg_right
    (neg_le_abs (m * (a-p) - shift b₁ slope * (2*k+1))) (neg_pos.mpr hs).le).trans hh
  have hid : shift b₁ slope * (-slope) = b₁ := by
    unfold shift
    rw [mul_neg, div_mul_cancel₀ _ hs.ne, neg_neg]
  have hz : 0 < m*(a-p)*(-slope) := by
    linarith only [hl,hε,hid,congrArg (fun x => x*k) hid, mul_nonneg hb.le hk]
  exact sub_pos.mp (pos_of_mul_pos_right (pos_of_mul_pos_left hz (neg_pos.mpr hs).le) hm.le)

end Rotscc
