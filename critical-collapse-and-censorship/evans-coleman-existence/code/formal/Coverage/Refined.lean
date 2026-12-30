module
public import Coverage.Charts
public import Contours.Residual

/-! On ordinary charts a short Taylor polynomial often gives a tighter
bound on the doubled disk. The coefficient intervals must enclose the
exact DFT of the local samples, including sample uncertainty and rounding. -/
@[expose] public section
namespace Coverage
open ModeBounds Contours Metric

variable {g : Chart} {f : ℂ → ℂ} {ω : ℂ} {t : ℕ}

theorem LocalBound.truncate (h : LocalBound f g) (t : ℕ)
    {r : ℝ} {z : ℂ} (hz : ‖z‖ ≤ r) (hr : r / 2^g.p ≤ 1/2) :
    ‖f z - synth t (coefficient f) z‖ ≤ 2 * 2^g.b * (r/2^g.p)^t := by
  have hp : (0:ℝ) < 2^g.p := by positivity
  have hr0 := (norm_nonneg _).trans hz
  have h' : z ∈ ball (0:ℂ) (2^g.p) := by
    rw [mem_ball,dist_zero_right]
    linarith [(div_le_iff₀ hp).mp hr]
  have he := Complex.hasSum_taylorSeries_on_ball
    (h.analytic.diffContOnCl_ball Set.Subset.rfl).differentiableOn h'
  have hf : HasSum (fun n ↦ coefficient f n * z^n) (f z) := by
    convert he with n
    · simp only [coefficient,sub_zero,smul_eq_mul]
      ring
  have ht := (hasSum_nat_add_iff' t).mpr hf
  have hs := (hasSum_geometric_of_lt_one (show (0:ℝ) ≤ 1/2 by norm_num)
    (by norm_num)).mul_left (2^g.b * (r/2^g.p)^t)
  apply le_trans (ht.norm_le_of_bounded hs ?_) (le_of_eq (by ring))
  intro i
  rw [norm_mul,norm_pow]
  apply (mul_le_mul (h.coeff (i+t)) (pow_le_pow_left₀ (norm_nonneg _) hz (i+t))
    (by positivity) (by positivity)).trans
  rw [mul_assoc, ← mul_pow, one_div, inv_mul_eq_div, pow_add, mul_comm ((r/2^g.p)^i), ← mul_assoc]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hr i) (by positivity)

theorem LocalBound.alias_coefficient (h : LocalBound f g)
    (hk : 0 < g.k) (hp : 0 < g.p) (hω : IsPrimitiveRoot ω g.k) {j : ℕ} (hj : j < g.k) :
    ‖fourier ω g.k (fun i ↦ f (ω^i)) j - coefficient f j‖ ≤
      2 * 2^g.b * (1/2^g.p)^g.k := by
  have hq := sample_error hk hω (fun i ↦ f (ω^i))
    (fun i ↦ synth g.k (coefficient f) (ω^i)) j
  rw [poly_fourier hk hω (coefficient f) hj] at hq
  apply hq.trans
  rw [div_le_iff₀ (by positivity), mul_comm _ (g.k:ℝ)]
  apply Finset.sum_le_card_nsmul _ _ (2 * 2^g.b * (1/(2:ℝ)^g.p)^g.k) ?_ |>.trans
  · simp
  intro i _
  have hu : (2:ℝ) ≤ 2^g.p := by
    simpa using pow_le_pow_right₀ (show (1:ℝ) ≤ 2 by norm_num) hp
  exact h.truncate _ (by rw [norm_pow,hω.norm'_eq_one hk.ne',one_pow])
    (one_div_le_one_div_of_le (by norm_num) hu)

theorem doubled_disk (h : LocalBound f g)
    (hk : 0 < g.k) (hp : 2 ≤ g.p) (hω : IsPrimitiveRoot ω g.k)
    (ht : t ≤ g.k) {z : ℂ} (hz : ‖z‖ ≤ 2)
    {A : ℝ} (ha : ∑ j ∈ Finset.range t,
        ‖fourier ω g.k (fun i ↦ f (ω^i)) j‖ * 2^j ≤ A) :
    ‖f z‖ ≤ A + 2 * 2^g.b * (2/2^g.p)^t + 2^t * (2 * 2^g.b * (1/2^g.p)^g.k) := by
  have hu : 2 / (2:ℝ)^g.p ≤ 1/2 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    simpa [sq] using pow_le_pow_right₀ (show (1:ℝ) ≤ 2 by norm_num) hp
  have hp' : 0 < g.p := by omega
  have hs : ∑ j ∈ Finset.range t, (2:ℝ)^j ≤ 2^t := by
    clear ht ha
    induction t with
    | zero => simp
    | succ t ih => rw [Finset.sum_range_succ,pow_succ]; linarith
  let E := 2 * (2:ℝ)^g.b * (1/2^g.p)^g.k
  have hb : ‖synth t (coefficient f) z‖ ≤ A + 2^t * E := by
    apply (norm_sum_le _ _).trans
    apply le_trans _ (add_le_add ha (mul_le_mul_of_nonneg_right hs (by unfold E; positivity)))
    rw [Finset.sum_mul,← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro j hj
    rw [norm_mul,norm_pow,mul_comm _ E,← add_mul]
    apply mul_le_mul _ (pow_le_pow_left₀ (norm_nonneg _) hz j) (by positivity) (by unfold E; positivity)
    have hc := h.alias_coefficient hk hp' hω (lt_of_lt_of_le (Finset.mem_range.mp hj) ht)
    rw [norm_sub_rev] at hc
    exact (norm_le_norm_add_norm_sub' _ _).trans (add_le_add_right hc _)
  have he := (norm_le_norm_add_norm_sub' _ _).trans (add_le_add hb (h.truncate t hz hu))
  unfold E at he
  linarith only [he]
end Coverage
