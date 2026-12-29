module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity

/-! Complex circle multiplier. The coefficient K is real and may already
include a frequency-dependent correction. The condition p > 0 is essential. -/
@[expose] public section
noncomputable section
namespace Rotscc
open Complex

def circleForm (p K q u g r v₀ : ℝ) (z v : ℂ) : ℝ :=
  p * normSq z + 2 * (u - g*r) * (v.re*z.re + v.im*z.im) +
  (K - q^2 + u^2 + g^2*(r^2-v₀^2) - 2*g*(r*u+q*v₀)) / p * normSq v

theorem circle_identity {p : ℝ} (hp : 0 < p) (K q u g r v₀ : ℝ) (z v : ℂ) :
    circleForm p K q u g r v₀ z v =
      p * normSq (z + (↑((u - g*r)/p) : ℂ) * v) +
      (K - (q + g*v₀)^2) / p * normSq v := by
  simp only [circleForm, normSq_apply, add_re, add_im, mul_re, mul_im, ofReal_re, ofReal_im]
  field_simp
  ring

theorem circle_real_gauge {p : ℝ} (hp : 0 < p) (K q u g r : ℝ) (z v : ℂ) :
    p * normSq z + 2*(u-g*r) * (v.re*z.re + v.im*z.im) +
    (K - q^2 + u^2 + g^2*r^2 - 2*g*r*u) / p * normSq v =
    p * normSq (z + (↑((u - g*r)/p) : ℂ) * v) + (K - q^2) / p * normSq v := by
  simpa [circleForm, mul_assoc] using circle_identity hp K q u g r 0 z v

theorem circle_coercivity {p K q u g r v₀ : ℝ} (hp : 0 < p)
    (hK : (q + g*v₀)^2 < K) {z v : ℂ} (hv : v ≠ 0) :
    0 < circleForm p K q u g r v₀ z v := by
  rw [circle_identity hp]
  exact add_pos_of_nonneg_of_pos (mul_nonneg hp.le (normSq_nonneg _))
    (mul_pos (div_pos (sub_pos.mpr hK) hp) (normSq_pos.mpr hv))

theorem endpoint_concavity {l h t α β γ : ℝ}
    (hl : l ≤ t) (hh : t ≤ h) (hd : l < h) (ha : α ≤ 0)
    (h₁ : 0 < α*l^2 + β*l + γ) (h₂ : 0 < α*h^2 + β*h + γ) :
    0 < α*t^2 + β*t + γ := by
  have x := sub_nonneg.mpr hh
  have y := sub_nonneg.mpr hl
  have d := sub_pos.mpr hd
  apply pos_of_mul_pos_right _ d.le
  have hpos : 0 < (h-t)*(α*l^2+β*l+γ) + (t-l)*(α*h^2+β*h+γ) := by
    rcases hl.eq_or_lt with he | hb
    · exact add_pos_of_pos_of_nonneg (mul_pos (by linarith) h₁) (mul_nonneg y h₂.le)
    · exact add_pos_of_nonneg_of_pos (mul_nonneg x h₁.le) (mul_pos (sub_pos.mpr hb) h₂)
  nlinarith only [hpos, mul_nonneg (neg_nonneg.mpr ha) (mul_nonneg d.le (mul_nonneg x y))]

theorem tilt_weight (Y χ dχ : ℝ) :
    let Q := 1 + χ^2
    Y^2 + (dχ/2-χ*Y)^2 = Q*(Y-χ*dχ/(2*Q))^2 + dχ^2/(4*Q) := by
  intro Q
  have hp : 0 < Q := by unfold Q; positivity
  field_simp
  unfold Q
  ring

end Rotscc
