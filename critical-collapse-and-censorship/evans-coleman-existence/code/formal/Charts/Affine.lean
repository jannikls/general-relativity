module
public import Charts.Series

/-! Re-expansion of an absolutely convergent coefficient error. A and B
are the displacement and multiplier of a new local coordinate. -/
@[expose] public section
namespace Charts

noncomputable def term (e : ℕ → ℂ) (A B : ℂ) (n k : ℕ) : ℂ :=
  e n * (B^k * A^(n-k) * n.choose k)

theorem term_zero (e : ℕ → ℂ) (A B : ℂ) {n k : ℕ} (h : k ∉ Finset.range (n+1)) :
    term e A B n k = 0 := by
  have he : n < k := by simp at h; omega
  simp [term, Nat.choose_eq_zero_of_lt he]

theorem term_norm (e : ℕ → ℂ) (A B : ℂ) (n : ℕ) :
    HasSum (fun k ↦ ‖term e A B n k‖) (‖e n‖*(‖A‖+‖B‖)^n) := by
  rw [add_comm, add_pow, Finset.mul_sum]
  have h : HasSum (fun k ↦ ‖term e A B n k‖)
      (∑ k ∈ Finset.range (n+1), ‖term e A B n k‖) :=
    hasSum_sum_of_ne_finset_zero (fun k hk ↦ by rw [term_zero _ _ _ hk,norm_zero])
  simpa only [term,norm_mul,norm_pow,Complex.norm_natCast] using h

theorem affine_bound {e : ℕ → ℂ} {A B : ℂ} {R δ : ℝ}
    (size : ‖A‖+‖B‖ ≤ R) (err : HasSum (fun n ↦ ‖e n‖ * R^n) δ) :
    Summable (fun p : ℕ × ℕ ↦ ‖term e A B p.1 p.2‖) ∧
    Summable (fun k ↦ ‖∑' n, term e A B n k‖) ∧ (∑' k, ‖∑' n, term e A B n k‖) ≤ δ := by
  let g := fun n k ↦ ‖term e A B n k‖
  have hrow (n : ℕ) : HasSum (g n) (‖e n‖*(‖A‖+‖B‖)^n) := term_norm e A B n
  have hn (n : ℕ) : (∑' k, g n k) ≤ ‖e n‖ * R^n := by
    rw [(hrow n).tsum_eq]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) size _) (norm_nonneg _)
  have he := Summable.of_nonneg_of_le (fun n ↦ tsum_nonneg (fun _ ↦ norm_nonneg _))
    hn err.summable
  have hg : Summable (Function.uncurry g) :=
    (summable_prod_of_nonneg (fun _ ↦ norm_nonneg _)).mpr ⟨fun n ↦ (hrow n).summable, he⟩
  have hu : Summable (fun k ↦ ∑' n, g n k) := hg.prod_symm.prod
  have hc (k : ℕ) : ‖∑' n, term e A B n k‖ ≤ ∑' n, g n k :=
    norm_tsum_le_tsum_norm (hg.prod_symm.prod_factor k)
  have hs := Summable.of_nonneg_of_le (fun _ ↦ norm_nonneg _) hc hu
  refine ⟨hg, hs, (hs.tsum_le_tsum hc hu).trans ?_⟩
  rw [hg.tsum_comm]
  exact hasSum_le hn he.hasSum err

theorem affine_identity {e : ℕ → ℂ} {A B : ℂ} {R δ : ℝ}
    (size : ‖A‖+‖B‖ ≤ R) (err : HasSum (fun n ↦ ‖e n‖ * R^n) δ)
    {z : ℂ} (hz : ‖z‖ ≤ 1) :
    (∑' k, (∑' n, term e A B n k) * z^k) = ∑' n, e n * (A+B*z)^n := by
  let f := fun n k ↦ term e A B n k * z^k
  have he := (affine_bound size err).1
  have hs : Summable (Function.uncurry f) := by
    apply Summable.of_norm
    apply Summable.of_nonneg_of_le (fun _ ↦ norm_nonneg _) _ he
    intro p
    dsimp [Function.uncurry, f]
    rw [norm_mul, norm_pow]
    exact mul_le_of_le_one_right (norm_nonneg _) (pow_le_one₀ (norm_nonneg _) hz)
  have hc (k : ℕ) : Summable (fun n ↦ term e A B n k) :=
    (he.prod_symm.prod_factor k).of_norm
  calc
    _ = ∑' k, ∑' n, f n k := tsum_congr fun k ↦ ((hc k).tsum_mul_right (z^k)).symm
    _ = ∑' n, ∑' k, f n k := hs.tsum_comm
    _ = _ := by
      apply tsum_congr
      intro n
      have h0 (k : ℕ) (hk : k ∉ Finset.range (n+1)) : f n k = 0 := by
        dsimp [f]
        rw [term_zero _ _ _ hk, zero_mul]
      rw [tsum_eq_sum h0, add_comm A, add_pow, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro k _
      dsimp [f, term]
      rw [mul_pow]
      ring

theorem reversed_ranges :
    (28/55:ℝ) + 28/55 ≤ 6/5 ∧ (4/5:ℝ) + 4/35 ≤ 6/5 ∧
    (4/5:ℝ) + 4/15 ≤ 6/5 ∧ (4/5:ℝ) + 2/5 ≤ 6/5 ∧
    1 < (28/55:ℝ) + 28/55 ∧ 1 < (4/5:ℝ) + 4/15 ∧ 1 < (4/5:ℝ) + 2/5 := by
  norm_num

end Charts
