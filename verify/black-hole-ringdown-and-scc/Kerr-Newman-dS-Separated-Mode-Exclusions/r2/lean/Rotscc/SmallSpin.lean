module

public import Rotscc.Gravity
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic.FieldSimp

/-! Azimuthal frequency estimates at 0 ≤ a ≤ 1/200. -/
@[expose] public section
noncomputable section
namespace Rotscc

def sigma (a : ℝ) : ℝ := a * (1 + a^2 / (scale + a^2))

theorem sigma_bound {a : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/200) :
    0 ≤ sigma a ∧ sigma a ≤ 0.005001 := by
  rw [sigma, scale_eq]
  have hw : a^2 ≤ (1/200 : ℝ)^2 := pow_le_pow_left₀ ha hb 2
  have hh : a^2 / (73345/4096+a^2) ≤ 1/5000 := by
    rw [div_le_iff₀ (by positivity)]
    linarith
  constructor
  · positivity
  · exact (mul_le_mul hb (add_le_add_right hh 1) (by positivity)
      (by norm_num)).trans (by norm_num)

theorem shift_constant : (0.005001:ℝ) * Real.sqrt 480 < 0.110 := by
  nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 480 by norm_num)]

theorem shift_ratio {a m j t s : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/200)
    (hm : m^2 ≤ j) (ht : 0 < t) (hs : 0 ≤ s) (h : j+s ≤ 480*t^2) :
    |sigma a * m / t| < 0.110 := by
  have hw : |m| ≤ Real.sqrt 480 * t := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [sq_abs, mul_pow, Real.sq_sqrt (by norm_num)]
    linarith
  have hσ := sigma_bound ha hb
  rw [abs_div, abs_mul, abs_of_nonneg hσ.1, abs_of_pos ht, div_lt_iff₀ ht]
  calc
    _ ≤ 0.005001 * (Real.sqrt 480 * t) := mul_le_mul hσ.2 hw (abs_nonneg _) (by norm_num)
    _ < _ := by rw [← mul_assoc]; exact mul_lt_mul_of_pos_right shift_constant ht

theorem biased_young {j : ℝ} (hj : 0 ≤ j) (Z : ℝ) :
    60 * 0.005001 * Real.sqrt j * |Z| + 86 * 0.005001^2 * j + 2 * 0.000025 * |Z|^2
      ≤ 0.022 * j + 1.25 * |Z|^2 := by
  have h := sq_nonneg ((15003/110000) * Real.sqrt j - (11/10) * |Z|)
  linarith only [h, Real.sq_sqrt hj, sq_nonneg |Z|, hj]

theorem biased_absorption {a j m : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/200)
    (hm : m^2 ≤ j) (Z : ℝ) :
    60 * |sigma a * m| * |Z| + 86 * |sigma a * m|^2 + 2 * a^2 * |Z|^2
      ≤ 0.022 * j + 1.25 * |Z|^2 := by
  have hj := (sq_nonneg m).trans hm
  have h₁ := sigma_bound ha hb
  have h₂ : |m| ≤ Real.sqrt j := by
    apply le_of_sq_le_sq _ (by positivity)
    rwa [sq_abs, Real.sq_sqrt hj]
  have h₃ : |sigma a * m| ≤ 0.005001 * Real.sqrt j := by
    rw [abs_mul, abs_of_nonneg h₁.1]
    exact mul_le_mul h₁.2 h₂ (abs_nonneg _) (by norm_num)
  have h₄ := pow_le_pow_left₀ (abs_nonneg _) h₃ 2
  rw [mul_pow, Real.sq_sqrt hj] at h₄
  have h₅ : a^2 ≤ 0.000025 := (pow_le_pow_left₀ ha hb 2).trans (by norm_num)
  exact le_trans (by linarith only [mul_le_mul_of_nonneg_right h₃ (abs_nonneg Z),
    h₄, mul_le_mul_of_nonneg_right h₅ (sq_nonneg |Z|)]) (biased_young hj Z)

end Rotscc
