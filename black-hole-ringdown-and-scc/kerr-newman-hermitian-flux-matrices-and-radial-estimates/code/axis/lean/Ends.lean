import Bulk
namespace KN
open AxisFactors
set_option maxHeartbeats 1500000

theorem leading_horizon_value (r : ℝ) :
    4-3*(1-r^2)+r*(4-(1-r^2)) = (1+r)^3 := by ring

theorem leading_infinity_value (r : ℝ) :
    4-3*(1-r^2)-r*(4-(1-r^2)) = (1-r)^3 := by ring

theorem eigen_H_norm (a r : ℝ) (ha : 0 < a) (hr : 0 < r) :
    1-(a^2-r^2)/(a+r)^2 = 2*r/(a+r) := by
  field_simp
  ring

theorem eigen_H_lower (a r : ℝ) (ha : 0 < a) (hr : 0 < r) :
    0 < 1-(a^2-r^2)/(a+r)^2 := by rw [eigen_H_norm a r ha hr]; positivity

theorem incoming_sign (a r t : ℝ) (ha : 0 < a) (hr : 0 < r) (ht : 0 < t) :
    0 < (1-(a^2-r^2)/(a+r)^2)*(4-3*(1-r^2)+r*(4-(1-r^2)))/t^3 := by
  rw [leading_horizon_value,eigen_H_norm a r ha hr]
  positivity

theorem outgoing_sign (a r t : ℝ) (ha : 0 < a) (hr : 0 < r) (h1 : r < 1) (ht : 0 < t) :
    ((a^2-r^2)/(a+r)^2-1)*(4-3*(1-r^2)-r*(4-(1-r^2)))/t^3 < 0 := by
  rw [leading_infinity_value]
  have h := eigen_H_lower a r ha hr
  exact div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (by linarith) (pow_pos (by linarith) 3)) (by positivity)

theorem signed_frequency (w : ℝ) (hw : w ≠ 0) : 0 < w*w^3 := by
  rw [show w*w^3=w^4 by ring]; positivity

theorem signed_horizon_flux (w S j : ℝ) (hw : w ≠ 0) (hs : 0 < S) (hj : 0 ≤ j) :
    0 < w*(8*w*S*(j+w^2*S^2)) := by
  rw [show w*(8*w*S*(j+w^2*S^2)) = 8*w^2*S*(j+w^2*S^2) by ring]
  positivity

theorem signed_outgoing_flux (w q D c : ℝ) (hw : w ≠ 0) (hq : 0 < q) (hd : 0 < D) (hc : 0 < c) :
    w*(-D*c/(q*w^3)) < 0 := by
  rw [show w*(-D*c/(q*w^3)) = -(D*c/(q*w^2)) by field_simp]
  exact neg_neg_of_pos (by positivity)

theorem flux_error_left (v j E : ℝ) (hp : 0 < v) (hj : v ≤ j) (he : |E| ≤ v/2) :
    0 < j+E := by linarith [(abs_le.mp he).1]

theorem flux_error_right (v j E : ℝ) (hp : 0 < v) (hj : j ≤ -v) (he : |E| ≤ v/2) :
    j+E < 0 := by linarith [(abs_le.mp he).2]

theorem combined_flux_control (m a b l r s : ℝ) (hm : 0 < m)
    (hl : m*a ≤ l) (hr : m*b ≤ -r) (hs : l-r ≤ s) : a+b ≤ s/m := by
  apply (le_div_iff₀ hm).mpr
  linarith

theorem end_transverse (l r x : ℝ) (hl : 0 < l) (hr : r < 0) : l ≠ x^2*r := by
  have := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg x) hr.le
  linarith

theorem incoming_amplitude (Q : ℝ) (_h : Q ≠ 0) (hd : 1-Q^2 ≠ 0) :
    1-((2*Q^2/(1-Q^2))/(2*Q/(1-Q^2)))^2 = 1-Q^2 := by field_simp

theorem outgoing_amplitude (q : ℝ) (hq : q ≠ 0) :
    1-1/q = -(1-q)/q := by field_simp; ring

theorem horizon_current (h C a b x y : ℝ) :
    2*(a*(h*a-C*y)+b*(h*b+C*x)-x*(-h*x-C*b)-y*(-h*y+C*a)) =
      2*h*(a^2+b^2+x^2+y^2)-4*C*(a*y-b*x) := by ring

theorem skew_current_bound (a b x y : ℝ) :
    2*|a*y-b*x| ≤ a^2+b^2+x^2+y^2 := by
  rw [← abs_of_pos (by norm_num : (0:ℝ) < 2),← abs_mul,abs_le]
  constructor
  · nlinarith [sq_nonneg (a+y),sq_nonneg (b-x)]
  · nlinarith [sq_nonneg (a-y),sq_nonneg (b+x)]

theorem horizon_coercivity (h C n I : ℝ) (hh : |C| < h) (hn : 0 < n) (hi : 2*|I| ≤ n) :
    0 < 2*h*n-4*C*I := by
  have : C*I ≤ |C| * |I| := by rw [← abs_mul]; exact le_abs_self _
  nlinarith [mul_lt_mul_of_pos_right hh hn, mul_le_mul_of_nonneg_left hi (abs_nonneg C)]

theorem cone_outward (l E X Y : ℝ) (hl : 4*E < l) (he : 0 ≤ E)
    (hx : 0 < X) (hy : Y = X/2) :
    -l*Y+E*(X+Y) < (l*X-E*(X+Y))/2 := by
  subst Y
  nlinarith [mul_lt_mul_of_pos_right hl hx,mul_nonneg he hx.le]

theorem cone_growth (l E X Y : ℝ) (hl : 4*E ≤ l) (he : 0 ≤ E) (hx : 0 ≤ X) (hy : Y ≤ X/2) :
    l*X/2 ≤ l*X-E*(X+Y) := by
  nlinarith [mul_le_mul_of_nonneg_right hl hx,mul_le_mul_of_nonneg_left hy he]

theorem cone_wedge (x y : ℂ) (hx : ‖x‖ ≤ 1/2) (hy : ‖y‖ ≤ 1/2) : 3/4 ≤ ‖1-x*y‖ := by
  have h := norm_sub_norm_le (1:ℂ) (x*y)
  rw [norm_one,norm_mul] at h
  nlinarith [mul_le_mul hx hy (norm_nonneg y) (by norm_num)]

theorem rotated_gap (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a+b)^2 ≤ 2*(a^2+b^2) ∧ 0 ≤ a*b := by
  exact ⟨by nlinarith [sq_nonneg (a-b)],mul_nonneg ha hb⟩

theorem dichotomy_fraction (l M : ℝ) (hm : 0 < M) (hl : 8*M ≤ l) :
    M/l ≤ 1/8 := by
  apply (div_le_iff₀ (by linarith : 0 < l)).mpr
  linarith

theorem source_weighted (g z x : ℝ) (hx : x ≠ 0) : (x*z)*(g/x)=z*g := by field_simp

theorem source_close (I J K : ℝ) (hi : 0 ≤ I) (hj : 0 ≤ J) (_hk : 0 ≤ K) (h : I ≤ K*Real.sqrt I*Real.sqrt J) :
    I ≤ K^2*J := by
  rcases eq_or_lt_of_le hi with h0|h0
  · rw [← h0]; positivity
  have hh : Real.sqrt I ≤ K*Real.sqrt J := by
    apply (mul_le_mul_iff_right₀ (Real.sqrt_pos.mpr h0)).mp
    nlinarith [Real.sq_sqrt hi]
  have hsq := pow_le_pow_left₀ (Real.sqrt_nonneg I) hh 2
  rw [Real.sq_sqrt hi,mul_pow,Real.sq_sqrt hj] at hsq
  exact hsq

theorem static_angular (n : ℝ) : (n-1)*(n+2)+9/4 = (n+1/2)^2 := by ring

theorem static_separation (C E l : ℝ) (h : l^2=C^2+E) (hl : l+C ≠ 0) :
    l-C=E/(l+C) := by field_simp; nlinarith

theorem rn_charge_scaling (e : ℝ) (he : e ≠ 0) : e*(3/(2*(5*e/2)))=3/5 := by field_simp

theorem rn_shift : ((3:ℝ)/5)^2/27 = 1/75 := by norm_num

theorem rn_leading_negative : (1:ℝ)/100-1/27 < 0 := by norm_num

theorem rn_corrected_positive : (0:ℝ) < 1/100-(1-(9/10)^2)/27 := by norm_num

theorem rn_barrier_collapse (k : ℝ) (hk : 27 < k) :
    1/k-1/27 < 0 ∧ 0 < 1/k-(1-(1-1/k)^2)/27 := by
  have hk0 : 0 < k := by linarith
  constructor <;> field_simp <;> nlinarith

theorem static_source_cancel (a b u v : ℂ) (ha : a ≠ 0) :
    v-(a*((v-b*u)/a)+b*u)=0 := by field_simp; ring

theorem rescaled_residual (L C H K : ℝ) (h : L+C ≠ 0) :
    H/(L+C)+(L-C)*K = (H+(L^2-C^2)*K)/(L+C) := by field_simp; ring

noncomputable def fluxMatrix (Q D h d u y : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  let v := b21r Q D h d u y
  let z := b21i Q D h d u y
  !![(b11 D h d u y:ℂ), (v:ℂ) - z*Complex.I; (v:ℂ) + z*Complex.I, (b22 Q D h d u y:ℂ)]

theorem matrix_hermitian (Q D h d u y : ℝ) : (fluxMatrix Q D h d u y).IsHermitian := by
  unfold Matrix.IsHermitian
  ext i j
  fin_cases i <;> fin_cases j
  all_goals simp [fluxMatrix]
  ring

theorem matrix_certificate (Q A r w l d D h y u : ℝ) (hq : Q ≠ 0) (hD : 1-Q^2 ≠ 0)
    (hd : d = r^2-2*r+A+Q^2) (he : D = 1-Q^2) (hh : h = r-1)
    (hy : y = w/(1-Q^2)) (hu : u = (l-3/(2*Q))/Q) :
    -(fluxMatrix Q D h d u y).det = ((8 * raw Q w A l * d^4 : ℝ) : ℂ) := by
  unfold fluxMatrix
  dsimp only
  rw [hermitian_det, ← physical_det Q A r w l d D h y u hq hD hd he hh hy hu]
  push_cast
  ring

theorem far_real_gap (t nu : ℝ) (hn : 3/2 ≤ nu) :
    5/4 ≤ t^2-2*t+nu^2 := by nlinarith [sq_nonneg (t-1)]

theorem far_dipole (q : ℝ) (hq : 0 < q) (hl : q < 1) : 3/2-3/q ≠ -(3/2) := by
  intro h
  have he : 3/q = 3 := by linarith
  have := (div_eq_iff hq.ne').mp he
  linarith

theorem far_residue (b C beta : ℝ) (h : 2*b*C=3*(beta+2)) :
    -3*(1+beta)+2*b*C = 3 := by linarith

theorem gauge_diagonal (a b l N R : ℝ) (hn : N = a+l) (hr : R = a^2-b^2-l^2) :
    N^2+b^2+R=2*a*N := by rw [hn,hr]; ring

theorem gauge_mixed (a b l N R : ℝ) (hn : N = a+l) (hr : R = a^2-b^2-l^2) :
    -N^2+b^2+R = -2*l*N := by rw [hn,hr]; ring

theorem gauge_flux_rotation (a b R p d : ℝ) :
    (a*p-b*d)*(a*d-b*R*p)=(a^2+b^2*R)*p*d-a*b*(d^2+R*p^2) := by ring

theorem integrated_coercivity (E v b s eps : ℝ) (h0 : 0 ≤ E) (he : eps ≤ 1/2)
    (hu : v ≤ eps*E+b) (hm : E ≤ s+v) : E ≤ 2*(s+b) := by
  nlinarith [mul_le_mul_of_nonneg_right he h0]

end KN
