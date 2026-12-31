import Window
open Real
namespace Finite

-- Distinguish the translated and outer coordinates.
theorem two_radii (a x R H p w : ℝ) (ha : a ≠ 0) (hR : R^2 = a^2+x^2)
    (hp : H*p = a^2*w) :
    (a*R*w)^2 = (H*p)^2 + (H*p*(x/a))^2 := by
  rw [hp, mul_pow, mul_pow, hR]
  field_simp

theorem equator_break (a R w : ℝ) (ha : 0 < a) (hr : 0 < R) (hw : 0 < w) :
    (0:ℝ) < (a*R*w)^2 := by positivity

theorem finite_spin (p d y : ℝ) (hp : p ≠ 0) (hd : d ≠ 0) (h : 1+d ≠ 0) :
    8*(p^2*(1+d)^2*d/4)*(y/p)/(p*(d*(1+d)/2)) = 4*(1+d)*y := by
  field_simp; ring

theorem liouville_weight (a c : ℝ) (h : c ≠ 0) :
    -a^2/2 - a^2*(1-c^2)/(4*c^2) = -a^2*(1+1/c^2)/4 := by
  field_simp; ring

theorem site_slope (p x A B N N' : ℝ) (hp : p ≠ 0) (h : A ≠ 0) :
    (N'/A + N*B*x/A^3)*A/p = (N'+B*x*N/A^2)/p := by
  field_simp

theorem site_curvature (c m u x n v : ℝ) (h : c ≠ 0) :
    ((2*m+u*(n+x*v)/c^2+2*u^2*x^2*n/c^4)*c)/2 =
    m*c + u*(n+x*v)/(2*c)+u^2*x^2*n/c^3 := by
  field_simp

theorem helicity_residual (s m c l r q : ℝ) :
    (4*s*m*c-l)*q-4*s*r*q = (4*s*(m*c-r)-l)*q := by ring

theorem helicity_constant (s v b p : ℝ) (hb : b ≠ 0) (hp : p ≠ 0) :
    -2*(-2*s*v/p/(4*b))*v = s*v^2/(b*p) := by
  field_simp; ring

theorem signed_jump_break :
    max (0:ℝ) (-1) - max (-1) (-1) > 1-1 := by norm_num

theorem narrow_peak_break :
    ((1:ℝ)-1-1) < min 0 (min 1 0) := by norm_num

theorem erosion (f : ℝ → ℝ) (x u v d : ℝ) (hu : |u| ≤ d) (hv : |v| ≤ d)
    (m : ℝ) (hm : ∀ t, |t| ≤ 2*d → m ≤ f (x+t)) : m ≤ f (x+u+v) := by
  rw [add_assoc]
  apply hm
  exact (abs_add_le u v).trans (by linarith)

theorem tolerance_break :
    (1+46/10:ℝ)*92/10/10^6 > 1/10^5 := by norm_num

theorem tolerance_paid :
    (92/10:ℝ)/10^6 + 1/10^7 < 12/10^6 := by norm_num

theorem clipped_credit (s e : ℝ) (hs : 0 ≤ s) (h : s ≤ 46/10) (he : 0 ≤ e) :
    s^2-92/10*e ≤ (max 0 (s-e))^2 := by
  by_cases z : 0 ≤ s-e
  · rw [max_eq_right z]; exact KerrLift.credit_tolerance s e h he
  · rw [max_eq_left (le_of_not_ge z)]
    nlinarith [mul_le_mul_of_nonneg_right h hs]

theorem threshold_amplitude (t h : ℝ) (ht : t^2 ≤ (3/2)^2) (hh : h ≤ 1501/1000) :
    (1+t^2)*(5+h) ≤ (46/10)^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hh (show 0 ≤ 1+t^2 by positivity)]

theorem row_lower (u z p : ℝ) (hu : 1/10 ≤ u) (hz : z ≤ 10^6)
    (hp : 0 ≤ p) (e : u = p*z) : 1/10^7 ≤ p := by
  nlinarith [mul_le_mul_of_nonneg_left hz hp]

theorem linear_center (v e c b : ℝ) :
    (v*e)^2 - 2*b*(v*e) - c*(v^2 - 2*b*v) =
      v^2*(e^2-c) - 2*b*v*(e-c) := by ring

theorem far_center (v e c r : ℝ) :
    (r*(v*e)^2 - 2*(v*e)) - c*(r*v^2-2*v) =
    r*v^2*(e^2-c) - 2*v*(e-c) := by ring

theorem center_error (e c : ℝ) :
    e^2-c=(e-c)*(e+c) - c*(1-c) := by ring

theorem cosine_defect (z c : ℝ) (hs : z^2+c^2=1) (hc : 999/1000 ≤ c) :
    1-c ≤ 51/100*z^2 := by nlinarith [sq_nonneg (c-1)]

theorem root_error (f w D : ℝ) (h : |f-w| ≤ D) :
    |f^2-w^2| ≤ D*(2*|w|+D) := by
  have hh : |f+w| ≤ 2*|w|+D := by
    rw [show f+w=(f-w)+(w+w) by ring]
    exact (abs_add_le _ _).trans (by linarith [abs_add_le w w])
  rw [show f^2-w^2 = (f-w)*(f+w) by ring, abs_mul]
  exact mul_le_mul h hh (abs_nonneg _) ((abs_nonneg _).trans h)

theorem oscillator_price (l y k g : ℝ) (hg : g ≠ 0) (hl : l ≠ 0) :
    ((y^2-k)/g)^2 + 8*y - (-2*l*k-l^2*g^2-8/l) =
    ((y^2-k)/g-l*g)^2 + 2*l*(y+2/l)^2 := by
  field_simp; ring

theorem screen_absorption (u y b : ℝ) : 4*b*u*y^3 ≤ u^2*y^4+4*b^2*y^2 := by
  nlinarith [sq_nonneg (u*y^2-2*b*y)]

theorem exterior_central (u c : ℝ) (hu : 399/100 ≤ u) (hc : c ≤ 1) :
    190 < (u^2-c)^2-8*u := by
  have : 149/10 ≤ u^2-c := by nlinarith
  nlinarith [sq_nonneg (u^2-c-149/10), sq_nonneg (u-399/100)]

theorem moment_step (m k g x : ℝ) (h : x = m + g*k) :
    x^2 = m^2+2*m*g*k+g^2*k^2 := by rw [h];ring

theorem chord (M B c : ℝ) (hc : c < 1) (h : M ≤ B+c*M) :
    M ≤ B/(1-c) := by rw [le_div_iff₀ (by linarith)]; nlinarith

theorem cutoff_residual (R e t n : ℝ) (hn : 0 < n) (h : R*n ≤ e+t) :
    R ≤ (e+t)/n := by rwa [le_div_iff₀ hn]

theorem level_count (v w y z : ℝ) (h1 : v ≤ w) (h2 : y ≤ z) (h3 : w < y) :
    v < z := by linarith

theorem dropped_gain (u v G L : ℝ) (hu : 0 ≤ u) (h : u ≤ v)
    (hg : 0 ≤ G) (hl : 0 ≤ L) : -v*L ≤ u*(G-L) := by
  nlinarith [mul_nonneg hu hg, mul_le_mul_of_nonneg_right h hl]

theorem curved_lattice (a g : ℝ) (ha : a ≤ 1/10^8) (hg : 31/10^5 ≤ g) :
    1.001*a ≤ (4/10^4-1/10^6)*g/10 := by linarith

theorem site_factor (c : ℝ) (hc : 9999/10000 ≤ c) :
    1/c ≤ 10002/10000 := by
  rw [div_le_iff₀ (by linarith)]; linarith

theorem center_theta (x : ℝ) (h : x^2 ≤ 1/10^4) :
    (9999/10000:ℝ)^2 ≤ 1-x^2 := by linarith

theorem first_ellipse (x : ℝ) (hx : x ≤ 1/20000000) :
    1/2 ≤ 501*(1/1000-x) := by linarith

theorem e_disk :
    (1+((78000:ℝ)+1/78000)/2)/40000000 < 1/1000 := by norm_num

theorem normalized_derivative (k e : ℝ) (h : e ≠ 0) :
    k^2*(2/e)/2 = k^2/e := by field_simp

theorem jet_step (j : ℝ) :
    (2*(j+1)*(j-2)+3) - (2*j*(j-3)+3) = 4*j-4 := by ring

theorem inner_step (b : ℝ) :
    (b+1)*(2-b) - b*(3-b) = 2-2*b := by ring

theorem root_slope_break :
    (1:ℝ)^2 + 4*1*1 ≠ (1+1)^2 - 2*1*0 - 1^2 := by norm_num

theorem scaled_strip : (1:ℝ)/10/10^6 = 1/10^7 := by norm_num

theorem cap_ratio : (1/10^8:ℝ)/(2/10^16)=50000000 := by norm_num

theorem ratio_sq (a x : ℝ) (ha : 0 < a) :
    (√(a^2+x^2)/a)^2 = 1+(x/a)^2 := by
  rw [div_pow, Real.sq_sqrt (by positivity), div_pow]
  field_simp
end Finite
