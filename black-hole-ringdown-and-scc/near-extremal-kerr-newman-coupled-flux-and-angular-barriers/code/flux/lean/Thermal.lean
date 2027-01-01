import KNRem
namespace Thermal
open Real

-- All norms except tau have been divided by sqrt(q/p), or q/p for covariance.
theorem ordered_exponents (X Z : ℝ) (hz : 0 < Z) (hx : Z ≤ X) :
    0 < exp (-X) ∧ exp (-X) ≤ exp (-Z) ∧ exp (-Z) < 1 := by
  exact ⟨exp_pos _, exp_le_exp.mpr (by linarith), exp_lt_one_iff.mpr (by linarith)⟩

theorem horizon_difference (d s a m : ℝ) :
    π*((1+d)^2*s+a^2*s-m*a) - π*((1-d)^2*s+a^2*s-m*a) = 4*π*d*s := by ring

theorem half_gap (τ : ℝ) (ht : τ ≤ 1/2) : 1/2 ≤ 1-τ := by linarith

theorem eta_square (x τ : ℝ) (ht : τ ≤ 1/2) :
    (x / sqrt (1-τ))^2 ≤ 2*x^2 := by
  rw [div_pow, Real.sq_sqrt (by linarith)]
  exact KNRem.eta_small x τ ht

theorem eta_bounds (x z η : ℝ) (hx : 0 ≤ x) (hxz : x ≤ z) (hz : z ≤ 1/2)
    (he : η^2 ≤ 2*x^2) : η^2 ≤ 1/2 ∧ η ≤ 3/2*z := by
  have : x^2 ≤ z^2 := by nlinarith
  constructor <;> nlinarith

theorem denominator (z : ℝ) (hz : 0 ≤ z) (hu : z ≤ 1/2) :
    3/4 ≤ 1-z^2 := by nlinarith

theorem occ_loss (x z : ℝ) (hx : 0 ≤ x) (hl : x ≤ z) (hz : z ≤ 1/2) :
    x^2 / (1-z^2) ≤ 2*z^2 := by
  have k := denominator z (hx.trans hl) hz
  rw [div_le_iff₀ (by linarith : 0 < 1-z^2)]
  nlinarith [mul_le_mul_of_nonneg_right k (sq_nonneg z)]

theorem c_excess (x z c : ℝ) (hl : 0 ≤ z) (hz : z ≤ 1/2)
    (hc : c^2 = (1-x^2)/(1-z^2)) : c^2 ≤ 1+2*z^2 := by
  have k := denominator z hl hz
  rw [hc, div_le_iff₀ (by linarith : 0 < 1-z^2)]
  nlinarith [mul_le_mul_of_nonneg_right k (sq_nonneg z), sq_nonneg x]

theorem c_bound (x z c : ℝ) (hl : 0 ≤ z) (hz : z ≤ 1/2)
    (hc : c^2 = (1-x^2)/(1-z^2)) : c ≤ 4/3 := by
  nlinarith [c_excess x z c hl hz hc]

theorem quadratic_step (z c η e : ℝ) (he : 0 ≤ e) (hη : 0 ≤ η)
    (ha : η^2 ≤ 1/2) (hb : η ≤ 3/2*z) (hc : c ≤ 4/3)
    (hd : c^2 ≤ 1+2*z^2) (hk : e^2+1 ≤ (c+η*e)^2) :
    e^2/2 ≤ 4*z*e+2*z^2 := by
  have h : c*η ≤ 2*z := by nlinarith [mul_le_mul_of_nonneg_right hc hη]
  nlinarith only [hk,hd,mul_le_mul_of_nonneg_right ha (sq_nonneg e),mul_le_mul_of_nonneg_right h he]

theorem small_conversion (z e : ℝ) (hz : 0 ≤ z)
    (h : e^2/2 ≤ 4*z*e+2*z^2) : e ≤ 10*z := by
  by_contra! hbad
  nlinarith [sq_nonneg (e-10*z), mul_le_mul_of_nonneg_right hbad.le hz, sq_pos_of_pos (sub_pos.mpr hbad)]

theorem small_difference (z η e h : ℝ) (hz : 0 ≤ z) (he : 0 ≤ e)
    (hb : η ≤ 3/2*z) (hc : e ≤ 10*z) (hd : h ≤ η*e) : h ≤ 15*z^2 := by
  nlinarith [mul_le_mul_of_nonneg_right hb he, mul_le_mul_of_nonneg_left hc hz]

theorem cov_step (τ z c h loss N : ℝ) (ht : 0 ≤ τ) (hz : 0 ≤ z) (hu : z ≤ 1/2)
    (hc : c ≤ 4/3) (hh : 0 ≤ h) (hd : h ≤ 15*z^2) (hl : loss ≤ 2*z^2)
    (hn : N ≤ 2*τ*((2*c+h)*h+loss)) : N ≤ 244*τ*z^2 := by
  have h8 : 2*c+h ≤ 8 := by nlinarith
  have k : (2*c+h)*h+loss ≤ 122*z^2 := by nlinarith [mul_le_mul_of_nonneg_right h8 hh]
  nlinarith only [hn,mul_le_mul_of_nonneg_left k ht]

theorem thermal_suppression (τ x z c e h N : ℝ)
    (ht : 0 ≤ τ) (ht' : τ ≤ 1/2) (hx : 0 ≤ x) (hl : x ≤ z) (hu : z ≤ 1/2)
    (hc : c^2 = (1-x^2)/(1-z^2)) (he : 0 ≤ e) (hh : 0 ≤ h)
    (hk : e^2+1 ≤ (c+(x/sqrt (1-τ))*e)^2)
    (hd : h ≤ (x/sqrt (1-τ))*e)
    (hn : N ≤ 2*τ*((2*c+h)*h+x^2/(1-z^2))) :
    e ≤ 10*z ∧ h ≤ 15*z^2 ∧ N ≤ 244*τ*z^2 := by
  have hz := hx.trans hl
  obtain ⟨ha,hb⟩ := eta_bounds x z _ hx hl hu (eta_square x τ ht')
  have cb := c_bound x z c hz hu hc
  have step := quadratic_step z c _ e he (by positivity) ha hb cb (c_excess x z c hz hu hc) hk
  have ce := small_conversion z e hz step
  have dh := small_difference z _ e h hz he hb ce hd
  exact ⟨ce,dh,cov_step τ z c h _ N ht hz hu cb hh dh (occ_loss x z hx hl hu) hn⟩

-- A shrinking transmission gap. Even at arbitrarily small z the scalar
-- norm inequalities allow conversion of order one.
theorem shrinking_gap (z : ℝ) (hz : 0 < z) :
    z^2/(1-(1-4*z^2)) = 1/4 := by field_simp; ring

theorem scalar_witness : (4/3:ℝ)^2 + 1 = (1+(1/2)*(4/3))^2 := by norm_num

theorem no_constant (C : ℝ) (hc : 0 < C) :
    ∃ z : ℝ, 0 < z ∧ z ≤ 1/2 ∧ C*z < 4/3 := by
  refine ⟨1/(2+C),by positivity,?_,?_⟩
  · rw [div_le_iff₀ (by positivity)]; linarith
  · rw [← mul_div_assoc, div_lt_iff₀ (by positivity)]; linarith

theorem covariance_expand (c h t r : ℝ) :
    2*t*(c+h)^2-2*r*t = 2*t*((2*c+h)*h+(c^2-r)) := by ring
end Thermal
