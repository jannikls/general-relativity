module
public import Charts.Weighted
public import Mathlib.Analysis.Normed.Lp.lpSpace
public import Mathlib.Analysis.Normed.Ring.InfiniteSum

/-!
Concrete Banach space of absolutely summable Taylor tails over a
complete normed algebra, e.g. complex scalars or disk-algebra data.
Index zero here denotes the first discarded index. The inverse may
depend on the index, frequency and component pair. The regular kernel
is in unshifted indices and may have zero constant coefficient.
-/
@[expose] public section
namespace Charts

abbrev Tail (R : Type*) [NormedRing R] := lp (fun _ : ℕ ↦ R) 1

variable {R : Type*} [NormedRing R]

theorem norm_sum (x : Tail R) : HasSum (fun n ↦ ‖x n‖) ‖x‖ := by
  simpa using lp.hasSum_norm (by simp) x

theorem mem_of_envelope {f : ℕ → R} {g : ℕ → ℝ} (hg : Summable g)
    (h : ∀ i, ‖f i‖ ≤ g i) : Memℓp f 1 := by
  apply (memℓp_gen_iff (by simp)).mpr
  simpa using Summable.of_nonneg_of_le (fun i ↦ norm_nonneg (f i)) h hg

theorem conv_envelope (a x : Tail R) :
    HasSum (fun n ↦ ∑ k ∈ Finset.range (n+1), ‖a k‖ * ‖x (n-k)‖) (‖a‖ * ‖x‖) := by
  have ha : Summable (fun k ↦ ‖‖a k‖‖) := by simpa using (norm_sum a).summable
  have hx : Summable (fun k ↦ ‖‖x k‖‖) := by simpa using (norm_sum x).summable
  have h := hasSum_sum_range_mul_of_summable_norm ha hx
  rw [(norm_sum a).tsum_eq, (norm_sum x).tsum_eq] at h
  exact h

theorem coeff_estimate (a x : Tail R) (n : ℕ) :
    ‖∑ k ∈ Finset.range (n+1), a k * x (n-k)‖ ≤
      ∑ k ∈ Finset.range (n+1), ‖a k‖ * ‖x (n-k)‖ := by
  apply (norm_sum_le _ _).trans
  exact Finset.sum_le_sum fun _ _ ↦ norm_mul_le _ _

noncomputable def conv (a x : Tail R) : Tail R :=
  ⟨fun n ↦ ∑ k ∈ Finset.range (n+1), a k * x (n-k),
    mem_of_envelope (conv_envelope a x).summable (coeff_estimate a x)⟩

theorem conv_norm (a x : Tail R) : ‖conv a x‖ ≤ ‖a‖ * ‖x‖ :=
  hasSum_le (coeff_estimate a x) (norm_sum (conv a x)) (conv_envelope a x)

theorem conv_sub (a x y : Tail R) : conv a (x-y) = conv a x - conv a y := by
  apply lp.ext
  funext n
  change (∑ k ∈ Finset.range (n+1), a k * (x (n-k) - y (n-k))) =
    (∑ k ∈ Finset.range (n+1), a k * x (n-k)) -
    (∑ k ∈ Finset.range (n+1), a k * y (n-k))
  simp only [mul_sub, Finset.sum_sub_distrib]

structure Entry (R : Type*) [NormedRing R] (h : ℝ) where
  d : ℕ → R
  bound : ∀ n, ‖d n‖ ≤ h

theorem Entry.estimate {h : ℝ} (D : Entry R h) (x : Tail R) (n : ℕ) :
    ‖D.d n * x n‖ ≤ h * ‖x n‖ := by
  apply (norm_mul_le _ _).trans
  exact mul_le_mul_of_nonneg_right (D.bound n) (norm_nonneg _)

noncomputable def Entry.apply {h : ℝ} (D : Entry R h) (x : Tail R) : Tail R :=
  ⟨fun n ↦ D.d n * x n, mem_of_envelope ((norm_sum x).mul_left h).summable (D.estimate x)⟩

theorem Entry.norm {h : ℝ} (D : Entry R h) (x : Tail R) : ‖D.apply x‖ ≤ h * ‖x‖ :=
  hasSum_le (D.estimate x) (norm_sum (D.apply x)) ((norm_sum x).mul_left h)

theorem Entry.sub {h : ℝ} (D : Entry R h) (x y : Tail R) :
    D.apply (x-y) = D.apply x - D.apply y := by
  apply lp.ext
  funext n
  exact mul_sub (D.d n) (x n) (y n)

variable {ι : Type*} [Fintype ι] {H G : ι → ι → ℝ} {w r : ι → ℝ}

noncomputable def recur (D : ∀ i j, Entry R (H i j)) (A : ι → ι → Tail R)
    (b x : ι → Tail R) (i : ι) : Tail R :=
  ∑ j, (D i j).apply (b j + ∑ t, conv (A j t) (x t))

theorem recur_bound (D : ∀ i j, Entry R (H i j)) (A : ι → ι → Tail R) (b : ι → Tail R)
    (hb : ∀ j, ‖b j‖ ≤ r j) (i : ι) :
    ‖recur D A b 0 i‖ ≤ act H r i := by
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro j _
  apply ((D i j).norm _).trans
  have hc : ∀ t, conv (A j t) 0 = 0 := by
    intro t
    simpa using conv_sub (A j t) 0 0
  have hh : 0 ≤ H i j := (norm_nonneg _).trans ((D i j).bound 0)
  apply mul_le_mul_of_nonneg_left _ hh
  simpa only [Pi.zero_apply, hc, Finset.sum_const_zero, add_zero] using hb j

theorem recur_lip (D : ∀ i j, Entry R (H i j)) (A : ι → ι → Tail R) (b : ι → Tail R)
    (ha : ∀ i j, ‖A i j‖ ≤ G i j) (x y : ι → Tail R) (i : ι) :
    ‖recur D A b x i - recur D A b y i‖ ≤ act H (act G (fun t ↦ ‖x t - y t‖)) i := by
  rw [recur,recur, ← Finset.sum_sub_distrib]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro j _
  rw [← Entry.sub, add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib]
  apply ((D i j).norm _).trans
  apply mul_le_mul_of_nonneg_left _ ((norm_nonneg _).trans ((D i j).bound 0))
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro t _
  rw [← conv_sub]
  exact (conv_norm _ _).trans (mul_le_mul_of_nonneg_right (ha j t) (norm_nonneg _))

/-- The nonnormal, index-dependent inverse acts after convolution.
All analytic inputs are now entry bounds, coefficient sums and one
finite-dimensional inequality on the weight vector. -/
theorem series_tail [Nonempty ι] [NormedAlgebra ℝ R] [CompleteSpace R] (D : ∀ i j, Entry R (H i j)) (A : ι → ι → Tail R) (b : ι → Tail R)
    (ha : ∀ i j, ‖A i j‖ ≤ G i j) (hb : ∀ j, ‖b j‖ ≤ r j)
    (hw : ∀ i, 0 < w i) {k : ℝ} (hk : 0 ≤ k) (hc : k < 1)
    (row : ∀ i, act H (act G w) i ≤ k * w i) :
    ∃ e, recur D A b e = e ∧ (∀ i, ‖e i‖ ≤ w i * weightedMax w (act H r) / (1 - k)) ∧
      ∀ u, recur D A b u = u → u = e :=
  weighted_tail (recur D A b) (fun i j ↦ (norm_nonneg _).trans ((D i j).bound 0))
    (fun i j ↦ (norm_nonneg _).trans (ha i j)) hw hk hc row
    (recur_bound D A b hb) (recur_lip D A b ha)

theorem recur_coeff (D : ∀ i j, Entry R (H i j)) (A : ι → ι → Tail R) (b x : ι → Tail R)
    (i : ι) (n : ℕ) :
    recur D A b x i n = ∑ j, (D i j).d n *
      (b j n + ∑ t, ∑ k ∈ Finset.range (n+1), A j t k * x t (n-k)) := by
  simp only [recur, FunLike.coe_sum, Finset.sum_apply]
  apply Finset.sum_congr rfl
  intro j _
  change (D i j).d n * (b j n + (∑ t, conv (A j t) (x t)) n) = _
  rw [FunLike.coe_sum, Finset.sum_apply]
  rfl

theorem tail_evaluation [NormedSpace ℂ R] [CompleteSpace R] (x : Tail R) (N : ℕ) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    Summable (fun n ↦ z^(N+n) • x n) ∧ ‖∑' n, z^(N+n) • x n‖ ≤ ‖x‖ := by
  have he (n : ℕ) : ‖z^(N+n) • x n‖ ≤ ‖x n‖ := by
    rw [norm_smul, norm_pow]
    exact mul_le_of_le_one_left (norm_nonneg _) (pow_le_one₀ (norm_nonneg z) hz)
  have hc : Summable (fun n ↦ z^(N+n) • x n) :=
    (Summable.of_nonneg_of_le (fun n ↦ norm_nonneg _) he (norm_sum x).summable).of_norm
  exact ⟨hc, hc.hasSum.norm_le_of_bounded (norm_sum x) he⟩

/-- Shrinking the independent variable leaves the residue separate.
The zero constant coefficient gives linear decay of the regular norm. -/
theorem shorter_norm (x : Tail R) (hx : x 0 = 0) {θ : ℝ} (hl : 0 < θ) (hu : θ ≤ 1) :
    Summable (fun n ↦ θ^n * ‖x n‖) ∧ (∑' n, θ^n * ‖x n‖) ≤ ‖x‖ * θ := by
  have he (n : ℕ) : θ^n * ‖x n‖ ≤ θ * ‖x n‖ := by
    rcases Nat.eq_zero_or_pos n with hn|hn
    · simp [hn,hx]
    exact Reduction.shortened_step hl hu n hn (norm_nonneg _)
  have hc := (norm_sum x).mul_left θ
  have hs := Summable.of_nonneg_of_le (fun n ↦ mul_nonneg (pow_nonneg hl.le n)
    (norm_nonneg (x n))) he hc.summable
  exact ⟨hs, by rw [mul_comm]; exact hasSum_le he hs.hasSum hc⟩

theorem finite_depth [Nonempty ι] (A : ι → ι → Tail R) (ha : ∀ i j, A i j 0 = 0)
    (hH : ∀ i j, 0 ≤ H i j) (hw : ∀ i, 0 < w i) {k : ℝ} (hk : 0 < k) :
    ∃ d : ℕ, ∀ i,
      act H (act (fun a b ↦ ∑' n : ℕ, ((1/2:ℝ)^d)^n * ‖A a b n‖) w) i ≤ k * w i :=
  dyadic_depth (G := fun i j ↦ ‖A i j‖) hH hw hk
    (fun d i j ↦ ∑' n : ℕ, ((1/2:ℝ)^d)^n * ‖A i j n‖)
    (fun d i j ↦ (shorter_norm (A i j) (ha i j) (by positivity)
      (pow_le_one₀ (by norm_num) (by norm_num))).2)

end Charts
