import AxisFactors
import Flux
namespace KN
open AxisFactors
set_option maxHeartbeats 1500000

theorem triangle_D (A q : ℝ) (ha : 0 ≤ A) (hs : A+q < 1) : 0 < 1-q := by linarith

theorem horizon_delta (r t : ℝ) : r^2-2*r+(1-t^2) = (r-1-t)*(r-1+t) := by ring

theorem delta_exterior (r t : ℝ) (ht : 0 ≤ t) (hr : 1+t < r) : 0 < r^2-2*r+(1-t^2) := by
  rw [horizon_delta]
  exact mul_pos (by linarith) (by linarith)

theorem trap_unique (A q R T : ℝ) (hs : A+q ≤ 1) (hr : 1 < R) (ht : 1 < T)
    (hR : c A q R = 0) (hT : c A q T = 0) : R = T := by
  rcases lt_trichotomy R T with h|h|h
  · exact False.elim ((neg_outside A q T R hs hr hR h).ne hT)
  · exact h
  · exact False.elim ((pos_inside A q T R hs ht hR h).ne' hT)

theorem trap_location (A q : ℝ) (ha : 0 ≤ A) (hq : 0 ≤ q) (hs : A+q ≤ 1) :
    ∃! R, 1 < R ∧ c A q R = 0 := by
  obtain ⟨R,⟨hl,_⟩,h⟩ := trap_exists A q ha hq hs
  have hr : 1 < R := by linarith
  exact ⟨R,⟨hr,h⟩,fun T k => trap_unique A q T R hs k.1 hr k.2 h⟩

theorem cubic_derivative (A q R : ℝ) :
    HasDerivAt (c A q) (-3*R^2+6*R-(A+2*q)) R := by
  unfold c
  convert ((((hasDerivAt_pow 3 R).neg.add ((hasDerivAt_pow 2 R).const_mul 3)).sub
    ((hasDerivAt_id R).const_mul (A+2*q))).sub_const A) using 1
  all_goals norm_num
  ring

theorem cubic_simple (A q R : ℝ) (ha : 0 ≤ A) (hq : 0 ≤ q) (hr : 2 ≤ R)
    (hR : c A q R = 0) : -3*R^2+6*R-(A+2*q) < 0 := by
  rcases eq_or_lt_of_le hr with h|h
  · subst R
    unfold c at hR
    linarith
  · nlinarith [mul_pos (by linarith : 0 < R) (sub_pos.mpr h)]

theorem trap_delta (A q R : ℝ) (ha : 0 ≤ A) (hr : 1 < R) (hc : c A q R = 0) :
    0 < R^2-2*R+A+q := by
  have h := trapping_cubic R A q
  rw [hc] at h
  have h0 : 0 < (R-1)*(R^2+A) := mul_pos (by linarith) (by nlinarith)
  exact (mul_pos_iff_of_pos_left (by linarith : 0 < 2*R)).mp (by linarith)

theorem maximum_formula (A q R : ℝ) (ha : 0 ≤ A) (hr : 1 < R) (hc : c A q R = 0) :
    (R^2-2*R+A+q)/(R^2+A)^2 = (R-1)/(2*R*(R^2+A)) := by
  have h := trapping_cubic R A q
  rw [hc] at h
  have hs : 0 < R^2+A := by nlinarith
  have hr0 : 0 < R := by linarith
  field_simp
  linarith

theorem maximum_bound (A R : ℝ) (ha : 0 ≤ A) (hr : 2 ≤ R) :
    (R-1)/(2*R*(R^2+A)) ≤ 1/16 := by
  have hr0 : 0 < R := by linarith
  apply (div_le_div_iff₀ (by positivity) (by norm_num : (0:ℝ) < 16)).2
  have h : 0 ≤ (R-2)*(R^2+2*R-4) := mul_nonneg (by linarith) (by nlinarith)
  nlinarith [mul_nonneg hr0.le ha]

theorem optical_log_s (A q r : ℝ) (ha : 0 ≤ A) (hr : 1 < r) (hd : 0 < r^2-2*r+A+q) :
    (r^2-2*r+A+q)/(r^2+A) *
      deriv (fun v => Real.log ((v^2-2*v+A+q)/(v^2+A)^2)) r = 2*c A q r/(r^2+A)^2 := by
  have hs : 0 < r^2+A := by nlinarith
  have h := (U_deriv A q r hs).log (by dsimp; positivity)
  rw [h.deriv]
  have hd2 : 0 < r*(r-2)+A+q := by nlinarith
  field_simp

theorem spin_product (Q : ℝ) (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) :
    2*(2*Q/(1-Q^2))*(3/(2*Q)) = 3*(2*Q^2/(1-Q^2)+2) := by field_simp; ring

theorem radial_dispersion (Q A r : ℝ) (hd : 1-Q^2 ≠ 0) :
    let S := r^2+A
    let d := r^2-2*r+A+Q^2
    (S+2*Q^2/(1-Q^2)*d)^2 - d*(2*Q/(1-Q^2)*(r-Q^2))^2 = S^2+A*(2*Q/(1-Q^2))^2*d := by
  dsimp only
  field_simp
  ring

theorem det_real_imag (t P v C l d : ℝ) :
    -((t:ℂ)-P*Complex.I)^2-d*((v:ℂ)+(C-l:ℝ)*Complex.I)*((v:ℂ)+(C+l:ℝ)*Complex.I) =
      ((P^2-t^2-d*(v^2-C^2+l^2):ℝ):ℂ) + ((2*t*P-2*d*C*v:ℝ):ℂ)*Complex.I := by
  push_cast
  linear_combination ((d:ℂ)*(l^2-C^2)-P^2)*Complex.I_sq

theorem signed_skew (Q A r w : ℝ) (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) :
    let S := r^2+A
    let d := r^2-2*r+A+Q^2
    2*(3/2*(r-1))*(w*(S+2*Q^2/(1-Q^2)*d))-2*d*(3/(2*Q))*(2*Q/(1-Q^2)*w*(r-Q^2)) =
      3*w*c A (Q^2) r := by
  dsimp only
  unfold c
  field_simp
  ring

theorem determinant_shift (l C w U g t : ℝ) :
    w^2-(l^2-g)*U+C^2*U-t^2 = w^2-((l-C)*(l+C)-g)*U-t^2 := by ring

theorem x_factor (A q R r : ℝ) (hc : c A q R = 0) :
    (R-1)*(r^2+A)^2 - 2*R*(R^2+A)*(r^2-2*r+A+q) =
      (r-R)^2*((R-1)*(r^2+2*R*r+R^2)-2*(R^2+A)) := by
  unfold c at hc
  linear_combination (R^2+A)*hc

theorem x_core_at_one (A q R : ℝ) (ha : 0 ≤ A) (h : A+q ≤ 1) (hr : 2 ≤ R) (hc : c A q R = 0) :
    0 ≤ (R-1)*(1+2*R+R^2)-2*(R^2+A) := by
  have e := x_factor A q R 1 hc
  have k : 0 ≤ (R-1)*(1^2+A)^2 := mul_nonneg (by linarith) (sq_nonneg _)
  have f : 0 ≤ 2*R*(R^2+A)*(1-A-q) := by
    have hr0 : 0 < R := by linarith
    exact mul_nonneg (by positivity) (by linarith)
  apply (mul_nonneg_iff_of_pos_left (by nlinarith : 0 < (1-R)^2)).mp
  nlinarith

theorem x_strict (R r A : ℝ) (hr : 1 < r) (hR : 2 ≤ R)
    (h0 : 0 ≤ (R-1)*(1+2*R+R^2)-2*(R^2+A)) :
    0 < (R-1)*(r^2+2*R*r+R^2)-2*(R^2+A) := by
  have e := mul_pos (by linarith : 0 < R-1)
    (by nlinarith [mul_pos (by linarith : 0 < R) (by linarith : 0 < r-1)] :
      0 < (r+R)^2-(1+R)^2)
  nlinarith

theorem x_zero (r R k : ℝ) (hk : 0 < k) : (r-R)*k = 0 ↔ r = R := by
  simp [hk.ne',sub_eq_zero]

theorem positive_rate (m x xp Up : ℝ) (hm : 0 < m) (hx : x ≠ 0)
    (hu : x*Up < 0) (he : Up = -2*m*x*xp) : 0 < xp := by
  have : 0 < 2*m*x^2*xp := by rw [he] at hu; nlinarith
  exact (mul_pos_iff_of_pos_left (by positivity : 0 < 2*m*x^2)).mp this

theorem barrier_degeneracy (m k gp x : ℝ) (hm : 0 < m) (hk : 0 < k) (hg : 0 < gp) :
    -x*k*(-2*m*x*gp) = 0 ↔ x = 0 := by simp [mul_eq_zero,hm.ne',hk.ne',hg.ne']

theorem barrier_positive (m k gp x : ℝ) (hm : 0 < m) (hk : 0 < k) (hg : 0 < gp) (hx : x ≠ 0) :
    0 < -x*k*(-2*m*x*gp) := by
  rw [show -x*k*(-2*m*x*gp) = 2*k*m*x^2*gp by ring]
  positivity

theorem small_k_gap (k U : ℝ) (hk : k ≤ 8) (hu : 0 ≤ U) (ht : U ≤ 1/16) :
    1/2 ≤ 1-k*U := by nlinarith [mul_nonneg (sub_nonneg.mpr hk) hu]

theorem large_k_gap (k U : ℝ) (h : 2 ≤ k*U) : 1-k*U ≤ -(k*U)/2 := by linarith

end KN
