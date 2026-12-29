module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-! Obstruction from phase quantization on a circle. -/

public section
namespace Rotscc

theorem radius_bound {μ z k r : ℝ} (hμ : 0 < μ) (hz : 0 < z)
    (hk : 0 ≤ k) (hr : 0 ≤ r) (he : μ * r ^ 2 ≤ z * k * r) :
    r ≤ z * (k / μ) := by
  rcases hr.eq_or_lt with h | h
  · rw [← h]
    exact mul_nonneg hz.le (div_nonneg hk hμ.le)
  rw [← mul_div_assoc, le_div_iff₀ hμ]
  exact le_of_mul_le_mul_right (by nlinarith only [he]) h

theorem phase_error {μ z k r h c Kbar : ℝ} {B HU CU2 : ℂ}
    (hμ : 0 < μ) (hz : 0 < z) (hk : 0 ≤ k) (hr : 0 ≤ r)
    (hh : 0 ≤ h) (hc : 0 ≤ c) (he : μ * r ^ 2 ≤ z * k * r)
    (hu : ‖HU‖ ≤ h * r) (hv : ‖CU2‖ ≤ c * r ^ 2)
    (hi : 0 = (Kbar : ℂ) - ((1 / z : ℝ) : ℂ) * B - HU - CU2) :
    |B.im| ≤ z ^ 2 * (k / μ) * (h + z * c * k / μ) := by
  have hb : B.im = -(z * (HU.im + CU2.im)) := by
    have him := congrArg Complex.im hi
    simp only [Complex.zero_im, Complex.sub_im, Complex.ofReal_im, Complex.mul_im,
      Complex.ofReal_re, zero_mul, add_zero] at him
    field_simp at him
    linarith
  have hr' := radius_bound hμ hz hk hr he
  have ht := (abs_add_le HU.im CU2.im).trans
    (add_le_add ((Complex.abs_im_le_norm HU).trans hu) ((Complex.abs_im_le_norm CU2).trans hv))
  rw [hb, abs_neg, abs_mul, abs_of_pos hz]
  calc
    _ ≤ z * (h * r + c * r ^ 2) := mul_le_mul_of_nonneg_left ht hz.le
    _ ≤ z * (h * (z * (k / μ)) + c * (z * (k / μ)) ^ 2) :=
      mul_le_mul_of_nonneg_left (add_le_add (mul_le_mul_of_nonneg_left hr' hh)
        (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hr hr' 2) hc)) hz.le
    _ = _ := by ring

theorem quantized_gap {g : ℝ} (N : ℤ) (hg : 0 ≤ g) :
    1 / 2 - g ≤ |(N : ℝ) + 1 / 2 - g| := by
  rcases le_or_gt 0 N with hp | hn
  · have h : (0 : ℝ) ≤ N := by exact_mod_cast hp
    exact le_trans (by linarith) (le_abs_self _)
  · have h : (N : ℝ) ≤ -1 := by exact_mod_cast Int.le_sub_one_of_lt hn
    exact le_trans (by linarith) (neg_le_abs _)

theorem signed_circle_obstruction {μ z k r h c Kbar g : ℝ} {B HU CU2 : ℂ} {N : ℤ}
    (hμ : 0 < μ) (hz : 0 < z) (hk : 0 ≤ k) (hr : 0 ≤ r)
    (hh : 0 ≤ h) (hc : 0 ≤ c) (he : μ * r ^ 2 ≤ z * k * r)
    (hu : ‖HU‖ ≤ h * r) (hv : ‖CU2‖ ≤ c * r ^ 2)
    (hi : 0 = (Kbar : ℂ) - ((1 / z : ℝ) : ℂ) * B - HU - CU2)
    (hg : 0 ≤ g) (_ht : g ≤ 1 / 2) (hn : B.im = (N : ℝ) + 1 / 2 - g)
    (hsmall : z ^ 2 * (k / μ) * (h + z * c * k / μ) < 1 / 2 - g) : False := by
  have hbound := phase_error hμ hz hk hr hh hc he hu hv hi
  rw [hn] at hbound
  exact (not_lt_of_ge ((quantized_gap N hg).trans hbound)) hsmall

/-- Exact difference between the two angular clearances. -/
theorem clearance_difference {w v : ℝ} (hw : 0 < w) (hv : 0 < v) (q j H : ℝ) :
    (j * (H + v) - q ^ 2 / v) - (j * (H + w) - q ^ 2 / w) =
      (v - w) * (j + q ^ 2 / (v * w)) := by
  field_simp
  ring

/-- At the candidate point each argument of the computed cap dominates
the spin distance. Upper endpoints preserve this comparison. -/
theorem cap_dominates_spin {d E N A B : ℝ}
    (hd : 0 ≤ d) (hd' : d ≤ 1 / 2) (hE : 9 * d ≤ E) (hn : 0 < N) (hn' : N ≤ 3)
    (ha : E / (192 / 100 * N) ≤ A) (hb : 1 / 2 ≤ B) : d ≤ min A B := by
  refine le_min (le_trans ?_ ha) (hd'.trans hb)
  rw [le_div_iff₀ (by linarith : 0 < (192 : ℝ) / 100 * N)]
  nlinarith [mul_le_mul_of_nonneg_left hn' hd]

/-- Near the critical radius use the derivative estimate. Elsewhere the
upper cap controls both the inverse frequency and the spin distance. -/
theorem shifted_clearance {e d cap K P b g : ℝ}
    (he : 0 < e) (hd : 0 ≤ d) (hk : 0 ≤ K) (hp : K + 1 / 10000 < P)
    (hb : e * P + 162 / 1000 * d ≤ 1 / 2 - b ∨
      (e ≤ cap ∧ d ≤ cap ∧ cap * P ≤ 1 / 2 - b))
    (hg : g - b ≤ 250 / 100000000 * (2 * e + 20 * d)) :
    e * K < 1 / 2 - g := by
  rcases hb with h | ⟨hec, hdc, h⟩
  · have hs := mul_lt_mul_of_pos_left hp he
    linarith
  · have hs := mul_lt_mul_of_pos_left hp (he.trans_le hec)
    have hK := mul_le_mul_of_nonneg_right hec hk
    linarith

/-- Final obstruction with the two alternatives and numerical allowance of (19). -/
theorem shifted_obstruction {e d cap K P b g : ℝ} {Y : ℂ} {n : ℤ}
    (he : 0 < e) (hd : 0 ≤ d) (hk : 0 ≤ K) (hp : K + 1 / 10000 < P)
    (hb : e * P + 162 / 1000 * d ≤ 1 / 2 - b ∨
      (e ≤ cap ∧ d ≤ cap ∧ cap * P ≤ 1 / 2 - b))
    (hg : g - b ≤ 250 / 100000000 * (2 * e + 20 * d))
    (hg0 : 0 ≤ g) (hq : Y.im = (n : ℝ) + 1 / 2 - g) (hy : |Y.im| ≤ e * K) : False := by
  rw [hq] at hy
  exact (not_lt_of_ge ((quantized_gap n hg0).trans hy)) (shifted_clearance he hd hk hp hb hg)

end Rotscc
