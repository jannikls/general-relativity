import SignedBounds
import KerrLift
open Real Finset KerrCap
namespace Window

-- The raw state in a radial trivialization fails already at the north pole.
theorem antipodal_value (L : ℝ) : L*(sin π)^2-2*(1-cos π) = -4 := by simp; norm_num
theorem gaussian_nonzero (L : ℝ) : 0 < exp (-2*L) := exp_pos _
theorem polar_lower (L t : ℝ) (h : 0 ≤ L) (ht : t ≤ 2) :
    exp (-2*L) ≤ exp (-L*t) := by apply exp_le_exp.mpr; nlinarith
theorem pole_singularity (A s r : ℝ) (ha : A ≤ -2) (hs : 0 < s) (hr : s ≤ r) :
    4/r ≤ A^2/s := by
  rw [div_le_div_iff₀ (by linarith : 0 < r) hs]
  nlinarith [mul_le_mul_of_nonneg_right (show 4 ≤ A^2 by nlinarith) hs.le]

-- A compact cubic multiplier in v = 1 - cos(rho).
def cutoff (x : ℝ) : ℝ := 1-3*x^2+2*x^3
theorem cutoff_ends : cutoff 0 = 1 ∧ cutoff 1 = 0 := by norm_num [cutoff]
theorem cutoff_ge (x : ℝ) (hx : 0 ≤ x) : 0 ≤ cutoff x := by
  have he : cutoff x = (1-x)^2*(1+2*x) := by unfold cutoff; ring
  rw [he]; positivity
theorem cutoff_le (x : ℝ) (hx : x ≤ 1) : cutoff x ≤ 1 := by
  unfold cutoff
  nlinarith [mul_nonneg (sq_nonneg x) (show 0 ≤ 3-2*x by linarith)]
theorem cutoff_slope (x : ℝ) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    |200*(6*x^2-6*x)| ≤ 300 := by
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (2*x-1)]
theorem cutoff_bend (x : ℝ) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    |200^2*(12*x-6)| ≤ 240000 := by rw [abs_le]; constructor <;> linarith

theorem localization (b r g : ℝ) (hb : 11/100 ≤ b) (hr : 99999/100000 ≤ r)
    (hg : g ≤ 1/10^6) : 12099*g ≤ b^2*r := by
  have h : (11/100:ℝ)^2 ≤ b^2 := by nlinarith
  linarith [mul_le_mul h hr (by norm_num) (sq_nonneg b)]

theorem latitude_chord (x y v : ℝ) (h : (y-x)^2 ≤ 2*v) (hv : v ≤ 1/100) :
    (y-x)^2 ≤ 1/50 := by linarith

theorem sin2_v (u v : ℝ) (hv : v = 1-cos u) :
    sin u^2 = v*(2-v) := by
  rw [hv]
  nlinarith [sin_sq_add_cos_sq u]

theorem local_sin (v : ℝ) (h0 : 0 ≤ v) (h1 : v ≤ 1/100) :
    199/100*v ≤ v*(2-v) ∧ v*(2-v) ≤ 2*v := by constructor <;> nlinarith

theorem field_bound (s F v : ℝ) (hs : 199/100*v ≤ s^2)
    (h : F^2 ≤ 32/9*v^3) : F^2 ≤ (134/100)^2*v^2*s^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hs (sq_nonneg v)]

theorem field_derivative_bound (s F v : ℝ) (hs : 199/100*v ≤ s^2) (hv : 0 ≤ v)
    (h : F^2 ≤ 32/9*v^3) : F^2 ≤ (95/100)^2*v*s^4 := by
  have hs2 := pow_le_pow_left₀ (by positivity) hs 2
  nlinarith [mul_le_mul_of_nonneg_left hs2 hv, pow_nonneg hv 3]

theorem field_expand (s B L : ℝ) (hs : s ≠ 0) :
    (L*s^2+B)^2/s^2-L^2*s^2 = 2*L*B+B^2/s^2 := by field_simp; ring

theorem energy_cancel (L t w f : ℝ) :
    2*L*(1-t)+2*L*(f-2*t)-8*(L*(1-t)+w)+2+6*L = 2*L*t+2+2*L*f-8*w := by ring

theorem linear_defect (L F s : ℝ) (hl : 0 ≤ L) (hf : 0 ≤ F) (hs : 0 ≤ s) :
    (2*L*F-8*s)^2 ≤ (2*L*F)^2 + (8*s)^2 := by
  nlinarith [mul_nonneg (mul_nonneg hl hf) hs]

theorem quadratic_defect (a b : ℝ) : (a-b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a+b)]

theorem angular_average (u : ℝ) : cos u^2+sin u^2 = 1 := by linarith [sin_sq_add_cos_sq u]

theorem position_expand (x y h w s : ℝ) (he : y = x*h+w*s) (hu : h^2+s^2 = 1) :
    y^2-x^2 = 2*x*h*w*s+(w^2-x^2)*s^2 := by
  rw [he]; nlinarith [congrArg (fun z => x^2*z) hu]

theorem angular_remainder (x w : ℝ) (hx : x^2 ≤ 1) (hw : w^2 ≤ 1) :
    |w^2-x^2| ≤ 1 := by rw [abs_le];constructor <;> nlinarith

theorem moment_linear : (4*(32/9:ℝ)*6/8+64)/2+(95/100)^2/4 < (614/100)^2 := by norm_num
theorem moment_quadratic : (2*(134/100:ℝ)^2)^2*(24/16) < (441/100)^2 := by norm_num
theorem moment_position : 2*(2:ℝ).sqrt < 2829/1000 := by
  nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
theorem energy_budget (g r : ℝ) (hg : 0 ≤ g) (hr : 0 ≤ r) :
    6.15*g + 8.1*r ≤ 8.44*g + 14.6*r := by linarith
theorem position_budget (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    2.829*u+2.2*v ≤ 2.83*u+2.5*v := by linarith

theorem projection_clip (W v e z : ℝ) (h : |v-z| ≤ e) (hw : z^2 ≤ W) :
    (max 0 (v-e))^2 ≤ W := by
  rcases le_total (v-e) 0 with he | he
  · rw [max_eq_left he]; nlinarith
  · rw [max_eq_right he]; nlinarith [(abs_le.mp h).2]

theorem weight_lower (r v : ℝ) (hr : 0 < r) (hv : r ≤ |v|) :
    1/v^2 ≤ 1/r^2 := by
  have h := pow_le_pow_left₀ hr.le hv 2
  rw [sq_abs] at h
  exact one_div_le_one_div_of_le (by positivity) h

theorem window_layer (v w : ℝ) (hv : 0 < v) (hw : v ≤ w) :
    0 ≤ 1/v^2-1/w^2 := by
  exact sub_nonneg.mpr (one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hv.le hw 2))

theorem layer_telescope (a b c : ℝ) :
    1/a^2-1/b^2+(1/b^2-1/c^2) = 1/a^2-1/c^2 := by ring

theorem cauchy_window (s z W : ℝ) (h : z^2 ≤ W) (hs : 0 ≤ s) (hz : s ≤ z) :
    s^2 ≤ W := (pow_le_pow_left₀ hs hz 2).trans h

theorem amplitude_window (eps g : ℝ) (hg : 0 ≤ g)
    (hu : eps ≤ 236/1000*g) : (764/1000*g)^2 ≤ (g-eps)^2 := by
  apply pow_le_pow_left₀ (by positivity); linarith

theorem direct_edge (t : ℝ) (ht : |t| < 0.011*24^2) : t-24^2/4 < -0.239*24^2 := by
  linarith [(abs_lt.mp ht).2]

theorem outer_jacobian (a R b : ℝ) (ha : a ≠ 0) (hr : R ≠ 0) :
    a^3*R^3*(2*b/(a^2*R^2)) = 2*b*(a*R) := by field_simp

theorem pole_chart (a : ℝ) (ha : a ≤ KerrLift.a0) : 10^6*a ≤ 1 := by unfold KerrLift.a0 at ha; linarith
theorem chart_seam : (1:ℝ) < 3.56*(53/100)^2 := by norm_num
theorem scaled_identity (C a R z : ℝ) (hr : R = a*z) :
    a^6*C*z^3 = a^3*R^3*C := by rw [hr]; ring

end Window
