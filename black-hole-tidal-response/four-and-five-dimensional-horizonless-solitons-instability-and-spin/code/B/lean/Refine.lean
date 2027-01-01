import Lift
open Real
namespace Refine

theorem winding_constraint (j s k h : ℝ) (hj : j ≠ 0) (hs : s ≠ 0)
    (hu : j+1/j = k*(s+1/s)) (hv : j-1/j = h*(s-1/s)) :
    (k^2-1)*(1+s^2)^2 = (h^2-1)*(1-s^2)^2 := by
  have he := Families.mass_diff s j hj hs
  rw [hu,hv] at he
  field_simp at he
  linarith

theorem winding_ratio (a b k h T : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hak : a^2 = k^2-1) (hbh : b^2 = h^2-1)
    (ht : 0 < T) (ht1 : T < 1)
    (hw : (k^2-1)*(1+T)^2 = (h^2-1)*(1-T)^2) :
    (b+a)*T = b-a := by
  have hs : (a*(1+T))^2 = (b*(1-T))^2 := by rw [mul_pow,mul_pow,hak,hbh]; exact hw
  have h1 : 0 < 1-T := by linarith
  have h2 : a*(1+T) = b*(1-T) := by
    exact le_antisymm (le_of_sq_le_sq hs.le (by positivity)) (le_of_sq_le_sq hs.ge (by positivity))
  linarith

theorem winding_gap (a b k h : ℝ) (ha : 0 < a) (hb : 0 < b) (hk : 1 < k)
    (hd : k+2 ≤ h) (hak : a^2 = k^2-1) (hbh : b^2 = h^2-1) : a+2 < b := by
  have : a < k := by nlinarith
  nlinarith

theorem winding_lower (a b T : ℝ) (ha : 0 < a) (hd : a+2 < b)
    (ht : (b+a)*T = b-a) : 1 < b*T := by
  have hb : 0 < b := by linarith
  apply lt_of_mul_lt_mul_left _ (by positivity : 0 ≤ b+a)
  nlinarith [congrArg (fun z : ℝ => b*z) ht]

theorem winding_penalty (b h T : ℝ) (hb : 0 < b) (hbh : b^2 = h^2-1)
    (ht : 1 < b*T) : h^2/(h^2-1) < 1+T^2 := by
  rw [← hbh, div_lt_iff₀ (by positivity)]
  have he : 1 < (b*T)^2 := by nlinarith
  rw [mul_pow] at he
  linarith

theorem cubic_amgm (a b c t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (_ht : 0 ≤ t) (he : a*b*c = t^3) : 3*t ≤ a+b+c := by
  have h := Families.triple_mean a b c ha hb hc
  rw [he] at h
  by_contra! hh
  have hlt := pow_lt_pow_left₀ hh (by positivity) (by decide : (3:ℕ) ≠ 0)
  linarith

theorem boost_product (a b c t : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (ht : 0 < t) (he : a*b*c = t^3) :
    (1+t^2)^3 ≤ (1+a^2)*(1+b^2)*(1+c^2) := by
  have h1 := cubic_amgm (a^2) (b^2) (c^2) (t^2) (by positivity) (by positivity)
    (by positivity) (by positivity) (by rw [show (t^2)^3 = (t^3)^2 by ring, ← he]; ring)
  have h2 := cubic_amgm ((a*b)^2) ((b*c)^2) ((c*a)^2) (t^4) (by positivity)
    (by positivity) (by positivity) (by positivity) (by rw [show (t^4)^3 = (t^3)^4 by ring, ← he]; ring)
  have h3 : a^2*b^2*c^2 = t^6 := by rw [show t^6 = (t^3)^2 by ring, ← he]; ring
  linarith

theorem penalty_absorbed (t : ℝ) (ht : 0 < t) (h1 : t < 1) :
    (1+(t^3)^2)*(1+t^3)^2 < (1+t^2)^3 := by
  have he : (1+t^2)^3-(1+(t^3)^2)*(1+t^3)^2 =
      t^2*(1-t)*(t^2+1)*(t^7+t^6+2*t^4+3*t^3+t^2+t+3) := by ring
  have : 0 < 1-t := by linarith
  apply sub_pos.mp; rw [he]; positivity

theorem fixed_winding (a b c t C E R : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (ht : 0 < t) (he : a*b*c = t^3) (hE : 0 < E) (hR : 0 < R)
    (hm : 27*C^2*((1+a^2)*(1+b^2)*(1+c^2)) ≤ E^3) :
    R*(27*C^2*(1+t^3)^2/E^3) ≤ R*((1+t^3)^2/(1+t^2)^3) := by
  have h := boost_product a b c t ha hb hc ht he
  have hg := (mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ 27*C^2)).trans hm
  apply mul_le_mul_of_nonneg_left _ hR.le
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [mul_le_mul_of_nonneg_right hg (sq_nonneg (1+t^3))]

theorem equal_boosts (t C E R : ℝ) (hc : 0 < C) (he : E^3 = 27*C^2*(1+t^2)^3) :
    R*(27*C^2*(1+t^3)^2/E^3) = R*((1+t^3)^2/(1+t^2)^3) := by
  rw [he]; field_simp

theorem three_charge_subextremal (k h t : ℝ) (hk : 1 < k) (hd : k+2 ≤ h)
    (ht : 0 < t) (h1 : t < 1)
    (hw : (k^2-1)*(1+t^3)^2 = (h^2-1)*(1-t^3)^2) :
    h^2/(h^2-1)*((1+t^3)^2/(1+t^2)^3) < 1 := by
  have hk2 : 0 < k^2-1 := by nlinarith
  have hh2 : 0 < h^2-1 := by nlinarith
  have ha := sqrt_pos.mpr hk2
  have hb := sqrt_pos.mpr hh2
  have hak := sq_sqrt hk2.le
  have hbh := sq_sqrt hh2.le
  have h3 : t^3 < 1 := by simpa using pow_lt_pow_left₀ h1 ht.le (by decide : (3:ℕ) ≠ 0)
  have hgap := winding_gap _ _ _ _ ha hb hk hd hak hbh
  have hr := winding_ratio _ _ _ _ _ ha hb hak hbh (by positivity) h3 hw
  have hlo := winding_lower _ _ _ ha hgap hr
  have hp := winding_penalty _ _ _ hb hbh hlo
  rw [← mul_div_assoc, div_lt_iff₀ (by positivity), one_mul]
  exact (mul_lt_mul_of_pos_right hp (by positivity)).trans (penalty_absorbed t ht h1)

end Refine
