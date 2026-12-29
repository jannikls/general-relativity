module

public import Rotscc.Infimum
public import Rotscc.Flux

/-! Margins used to transfer the static inequalities. All coefficient and
transport estimates enter as hypotheses, independently of the ODE identities. -/
@[expose] public section
noncomputable section
namespace Rotscc
set_option exponentiation.threshold 4096

theorem norm_criterion {A P V : ℝ} (h : A + Real.sqrt (P^2+V^2) < 0) :
    A < 0 ∧ P^2 + V^2 < A^2 := by
  have hp := Real.sqrt_nonneg (P^2+V^2)
  have hs : Real.sqrt (P^2+V^2) < -A := by linarith
  have hh := pow_lt_pow_left₀ hs hp (by decide : (2:ℕ) ≠ 0)
  rw [Real.sq_sqrt (by positivity), neg_sq] at hh
  exact ⟨by linarith,hh⟩

theorem growing_exclusion_margin {A P V g : ℝ} (hg : g ≤ -10^5)
    (h : A + Real.sqrt (P^2+V^2) ≤ g + 10^4 + (1+|g|)/10^800) :
    A < 0 ∧ P^2+V^2 < A^2 := by
  rw [abs_of_nonpos (by linarith : g ≤ 0)] at h
  exact norm_criterion (by linarith)

theorem tilted_exclusion_margin {A P V n t : ℝ} (hn : 1 ≤ n) (ht : 10^30*n ≤ t)
    (ha : A ≤ -t/10^16 + 10^6 + (n+t)/10^800)
    (hp : Real.sqrt (P^2+V^2) ≤ 10^5*n + (n+t)/10^800) :
    A < 0 ∧ P^2+V^2 < A^2 := by
  exact norm_criterion (by linarith)

theorem angular_errors {a n t g E I : ℝ}
    (hn : 1 ≤ n) (ht : |t| ≤ 10^30*n) (hg : |g| ≤ 10^5) (ha : a ≤ coupledWidth)
    (he : E ≤ 10^6*a*(n+|t|+|g|)) (hi : I ≤ 10^5*a*|g|) :
    E ≤ n/10^900 ∧ I ≤ 1/10^900 := by
  have hh := mul_le_mul_of_nonneg_right ha (show 0 ≤ n+|t|+|g| by
    linarith [abs_nonneg t,abs_nonneg g])
  have hk := mul_le_mul_of_nonneg_right ha (abs_nonneg g)
  unfold coupledWidth at hh hk
  constructor <;> linarith

theorem determinant_static {B n e : ℝ} (hn : 1 ≤ n)
    (hB : n/3 ≤ |B|) (he : |e| ≤ 4*G) : n^3/4 ≤ |B*n^2+e| := by
  have h := abs_sub_abs_le_abs_sub (B*n^2) (-e)
  rw [abs_mul, abs_of_nonneg (sq_nonneg n), abs_neg, sub_neg_eq_add] at h
  have h₃ := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1) hn 3
  unfold G at he
  linarith [mul_le_mul_of_nonneg_right hB (sq_nonneg n)]

theorem determinant_stable {D D₀ : ℂ} {n : ℝ} (hn : 1 ≤ n)
    (hd : n^3/4 ≤ ‖D₀‖) (h : ‖D-D₀‖ ≤ n^3/10^760) :
    n^3/5 ≤ ‖D‖ ∧ D ≠ 0 := by
  have hh := norm_sub_norm_le D₀ D
  rw [norm_sub_rev] at hh
  have hp : 0 < n^3 := pow_pos (by linarith) _
  have hx : n^3/5 ≤ ‖D‖ := by linarith
  exact ⟨hx, norm_pos_iff.mp (by linarith)⟩

theorem circle_row_margin {j k μ ρ : ℝ} (hj : 1 ≤ j) (hm : |μ| < 10^10)
    (hr : 0.005 < ρ-1) :
    (j+k^2)/10^60 < j/10^27 + (ρ-1)^2 * (k-μ)^2 := by
  have hμ := pow_lt_pow_left₀ hm (abs_nonneg _) (by decide : (2:ℕ) ≠ 0)
  rw [sq_abs] at hμ
  have hρ := pow_lt_pow_left₀ hr (by norm_num) (by decide : (2:ℕ) ≠ 0)
  linarith [mul_le_mul_of_nonneg_right hρ.le (sq_nonneg (k-μ)), sq_nonneg (k-2*μ),
    sq_nonneg (k-μ)]

theorem circle_error_absorbed {n F D : ℝ} (hne : 0 < (n*F)^2 + D^2) :
    (n*F*D + n^2*F^2)/10^500 < ((n*F)^2 + D^2)/10^60 := by
  linarith [sq_nonneg (n*F-D), sq_nonneg D]

end Rotscc
