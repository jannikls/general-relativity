import Geometry
namespace Deficit
open Real
noncomputable section
set_option maxHeartbeats 1300000
variable {x y a Q m L G : ℝ}

theorem mass_entropy (t : 2*m = (x+y)*e x y a) :
    (m/(X a)^2)^2+(j a m)^2 = (d x y a)^2*(1+z x y a/X a) := by
  have hm : m = (x+y)*e x y a/2 := by linarith
  have := xpos a
  unfold d j z
  rw [hm]
  field_simp
  unfold X
  ring

theorem warm_area (h : z x y a = 0) : (x+y)^2 = 1+a^2 := sub_eq_zero.mp h

theorem warm_product (h : z x y a = 0) :
    x*y = d x y a * X a + a^2 := by
  have := xpos a
  unfold d
  rw [div_mul_eq_div_div,div_mul_cancel₀ _ this.ne']
  unfold e
  linarith [warm_area h]

theorem warm_charge (h : z x y a = 0)
    (c : a^2+Q^2 = x*y*(e x y a-x*y)) :
    (d x y a)^2 = (q a Q)^2+a^2/X a := by
  have := xpos a
  have s := square_core c
  rw [h, warm_area h] at s
  unfold d q
  field_simp
  unfold X
  linarith

theorem warm_mass (t : 2*m = (x+y)*e x y a) (h : z x y a = 0) :
    (m/(X a)^2)^2 = (d x y a)^2-(j a m)^2 := by
  have H := mass_entropy t
  rw [h] at H
  simp at H
  linarith

theorem warm_spin (t : 2*m = (x+y)*e x y a) (h : z x y a = 0)
    (c : a^2+Q^2 = x*y*(e x y a-x*y)) :
    (j a m)^2 = (d x y a)^2*((d x y a)^2-(q a Q)^2) := by
  have H := certificate t c
  rw [h] at H
  unfold P at H
  simp at H
  linarith

theorem warm_open (h : z x y a = 0) (hxy : x < y)
    (c : a^2+Q^2 = x*y*(e x y a-x*y)) :
    4*(d x y a+((d x y a)^2-(q a Q)^2)) < 1 := by
  rw [warm_charge h c,add_sub_cancel_left]
  have hx := xpos a
  apply lt_of_mul_lt_mul_right _ hx.le
  rw [mul_assoc, add_mul, div_mul_cancel₀ _ hx.ne']
  have hp := warm_product h
  have hs := warm_area h
  change _ < 1 * (1+a^2)
  nlinarith [sq_pos_of_pos (sub_pos.mpr hxy)]

theorem uncharged_floor (v : ℝ) : ext 0 v = √(|v|) := by
  unfold ext E
  rw [show (0:ℝ)^4+4*v^2=(2*v)^2 by ring, sqrt_sq_eq_abs,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<2)]
  congr 1
  ring

theorem static_floor (u : ℝ) : ext u 0 = |u| := by
  unfold ext E
  rw [show u^4+4*(0:ℝ)^2=(u^2)^2 by ring, sqrt_sq (sq_nonneg u),
    show (u^2+u^2)/2=u^2 by ring, sqrt_sq_eq_abs]

theorem j_cap {r : ℝ} (hr : 0 < r) (ht : 4*(r+r^2) < 1) :
    r^2 < (3-2*√2)/4 := by
  have hs := sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)
  have hp := sqrt_nonneg (2:ℝ)
  have h : 2*r+1 < √2 := by nlinarith
  nlinarith

theorem warm_derivative (x y a m : ℝ) (t : 2*m = (x+y)*e x y a) (h : z x y a = 0) :
    Hp a m x = 2*(y-x)*(x^2+a^2) := by
  unfold Hp
  rw [t]
  unfold e
  have hs := warm_area h
  linear_combination (y-x)*hs

theorem warm_gap_product (h : z x y a = 0)
    (c : a^2+(0:ℝ)^2 = x*y*(e x y a-x*y)) :
    (x^2+a^2)*(y^2+a^2)=2*a^2*X a := by
  have t := warm_area h
  unfold e at c
  unfold X
  linear_combination -c + (x*y+a^2)*t

theorem warm_period (h : z x y a = 0)
    (c : a^2+(0:ℝ)^2 = x*y*(e x y a-x*y)) (ha : 0 < a) (hx : 0 < x) (hxy : x < y) :
    2*π/(y-x)*(a*(1-x^2)/(x^2+a^2)-a*(1-y^2)/(y^2+a^2)) = π*(x+y)/a := by
  have hy := hx.trans hxy
  have ht := sub_pos.mpr hxy
  have hr := warm_gap_product h c
  unfold X at hr
  field_simp
  linear_combination -(x+y)*(y-x)*hr

theorem temp_positive (hl : 0 < L) (hx : 0 < x) (hp : 0 < Hp a m x) :
    0 < T L a m x := by unfold T; positivity

theorem cosmo_negative (hl : 0 < L) (hy : 0 < y) (hp : Hp a m y < 0) :
    T L a m y < 0 := div_neg_of_neg_of_pos hp (by positivity)

theorem absolute_temperatures (hl : 0 < L) (hg : 0 < G)
    (hx : 0 < x) (hxy : x < y) (f : H a Q m x = 0) (g : H a Q m y = 0)
    (hp : 0 < Hp a m x) (hc : Hp a m y < 0) :
    (2*π*L/G)*ext (L*q a Q) (L^2*j a m) ≤ loss L G x y a ∧
    (loss L G x y a = (2*π*L/G)*ext (L*q a Q) (L^2*j a m) ↔
      |T L a m x| = |T L a m y|) := by
  rw [abs_of_pos (temp_positive hl hx hp), abs_of_neg (cosmo_negative hl (hx.trans hxy) hc)]
  exact physical_bound_and_iff hl hg hx hxy f g

theorem off_warm_strict (hl : 0 < L) (hg : 0 < G)
    (hx : 0 < x) (hxy : x < y) (f : H a Q m x = 0) (g : H a Q m y = 0)
    (ht : T L a m x ≠ -T L a m y) :
    (2*π*L/G)*ext (L*q a Q) (L^2*j a m) < loss L G x y a := by
  obtain ⟨le,eq⟩ := physical_bound_and_iff hl hg hx hxy f g
  exact lt_of_le_of_ne le (fun h => ht (eq.mp h.symm))

end
end Deficit

namespace MyersPerry

theorem product_step (u v c : ℝ) (hu : u ≤ 1) (hv : v ≤ 1) (hc : 0 ≤ c) :
    1+c*(1-u*v) ≤ (1+c*(1-u))*(1+c*(1-v)) := by
  have h := mul_nonneg (mul_nonneg hc (show 0 ≤ 1+c by linarith))
    (mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv))
  linarith

theorem trial_radius (x b : ℝ) (hb : b ≤ 1) :
    x^2+b*(1-b) ≤ (1+x^2)*(x^2*(1-b)+b) := by
  linarith [mul_nonneg (show 0 ≤ x^4 by positivity) (sub_nonneg.mpr hb),sq_nonneg b]

theorem odd_loss (x y : ℝ) :
    1-x^2*y^2-x*(1-y^2)-y*(1-x^2) = (1-x)*(1-y)*(1-x*y) := by ring

theorem even_loss (x y : ℝ) :
    ((x+y)*y*(1-x^2)+(1-y^2)*(1+x*y))-(x+y)*(x*(1-y^2)+y*(1-x^2)) =
    (1-x^2)*(1-y^2) := by ring

theorem h_ratio (x y a : ℝ) (hx : 0 < x) (hxy : x < y) :
    (1+a^2)/(y^2+a^2) = 1+(1-y^2)/(y^2-x^2)*(1-(x^2+a^2)/(y^2+a^2)) := by
  have hy := hx.trans hxy
  have hh : 0 < y^2-x^2 := by nlinarith
  field_simp
  ring

end MyersPerry
