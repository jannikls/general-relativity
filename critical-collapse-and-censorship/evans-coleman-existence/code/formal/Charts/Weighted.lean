module
public import Reduction.Resolvent

/-!
Product-space contraction in the original coordinates. Each component
may itself be a complete normed space of coefficient tails. The analytic
input is componentwise, before diagonal conjugation.
-/
@[expose] public section
namespace Charts

variable {ι : Type*} [Fintype ι]

noncomputable def act (A : ι → ι → ℝ) (x : ι → ℝ) (i : ι) : ℝ :=
  ∑ j, A i j * x j

theorem act_scale {A : ι → ι → ℝ} (ha : ∀ i j, 0 ≤ A i j)
    {x w : ι → ℝ} {a : ℝ} (h : ∀ i, x i ≤ w i * a) (i : ι) :
    act A x i ≤ act A w i * a := by
  unfold act
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun j _ ↦ by
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left (h j) (ha i j)

variable [Nonempty ι]

noncomputable def weightedMax (w v : ι → ℝ) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty (fun j ↦ v j / w j)

theorem weightedMax_le {v w : ι → ℝ} {b : ℝ} (hw : ∀ i, 0 < w i) :
    weightedMax w v ≤ b ↔ ∀ i, v i ≤ w i * b := by
  simp only [weightedMax, Finset.sup'_le_iff, Finset.mem_univ, forall_const]
  exact forall_congr' fun i ↦ by rw [div_le_iff₀ (hw i), mul_comm]

theorem weighted_tail {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] [CompleteSpace X]
    (Φ : (ι → X) → (ι → X)) {H G : ι → ι → ℝ} {w r : ι → ℝ} {k : ℝ}
    (hH : ∀ i j, 0 ≤ H i j) (hG : ∀ i j, 0 ≤ G i j)
    (hw : ∀ i, 0 < w i) (hk : 0 ≤ k) (hc : k < 1)
    (row : ∀ i, act H (act G w) i ≤ k * w i)
    (resid : ∀ i, ‖Φ 0 i‖ ≤ act H r i)
    (lip : ∀ x y i, ‖Φ x i - Φ y i‖ ≤ act H (act G (fun j ↦ ‖x j - y j‖)) i) :
    ∃ e, Φ e = e ∧ (∀ i, ‖e i‖ ≤ w i * weightedMax w (act H r) / (1 - k)) ∧
      ∀ u, Φ u = u → u = e := by
  let S : (ι → X) → (ι → X) := fun x i ↦ w i • x i
  let T : (ι → X) → (ι → X) := fun x i ↦ (w i)⁻¹ • x i
  have st : ∀ x, S (T x) = x := fun x ↦ funext fun i ↦ smul_inv_smul₀ (hw i).ne' _
  have normS : ∀ x i, ‖S x i‖ = w i * ‖x i‖ := by
    intro x i
    simp only [S, norm_smul, Real.norm_of_nonneg (hw i).le]
  have normT : ∀ x i, ‖T x i‖ = ‖x i‖ / w i := by
    intro x i
    simp only [T, norm_smul, norm_inv, Real.norm_of_nonneg (hw i).le, div_eq_inv_mul]
  let Ψ := fun x ↦ T (Φ (S x))
  have hr : ‖Ψ 0‖ ≤ weightedMax w (act H r) := by
    have sz : S 0 = 0 := by ext; simp [S]
    apply (pi_norm_le_iff_of_nonempty _).mpr
    intro i
    simp only [Ψ, sz, normT, div_le_iff₀ (hw i)]
    rw [mul_comm]
    exact (resid i).trans ((weightedMax_le hw).mp le_rfl i)
  have hl : ∀ x y, ‖Ψ x - Ψ y‖ ≤ k * ‖x-y‖ := by
    intro x y
    have hb (j : ι) : ‖S x j - S y j‖ ≤ w j * ‖x-y‖ := by
      have he : S x j - S y j = S (x-y) j := (smul_sub _ _ _).symm
      rw [he, normS]
      exact mul_le_mul_of_nonneg_left (norm_le_pi_norm _ j) (hw j).le
    apply (pi_norm_le_iff_of_nonempty _).mpr
    intro i
    have he : (Ψ x - Ψ y) i = T (Φ (S x) - Φ (S y)) i := (smul_sub _ _ _).symm
    rw [he, normT, div_le_iff₀ (hw i), Pi.sub_apply]
    apply (lip _ _ i).trans
    apply (act_scale hH (act_scale hG hb) i).trans
    rw [mul_right_comm k]
    exact mul_le_mul_of_nonneg_right (row i) (norm_nonneg _)
  obtain ⟨e,he,hb,hu⟩ := Reduction.native_tail Ψ (H := 1) (g := k) (r := weightedMax w (act H r))
    (by norm_num) hk (by simpa) (by simpa) (by simpa)
  simp only [one_mul] at hb
  refine ⟨S e, (st _).symm.trans (congrArg S he), ?_, ?_⟩
  · intro i
    rw [normS, mul_div_assoc]
    exact mul_le_mul_of_nonneg_left ((norm_le_pi_norm _ i).trans hb) (hw i).le
  intro u h
  have ht : Ψ (T u) = T u := by simp only [Ψ, st, h]
  exact (st _).symm.trans (congrArg S (hu _ ht))

/-- If the regular coefficient sum contracts at least linearly with
dyadic shortening, some depth suffices for a prescribed positive target. -/
theorem dyadic_depth {H G : ι → ι → ℝ} {w : ι → ℝ} {k : ℝ}
    (hH : ∀ i j, 0 ≤ H i j) (hw : ∀ i, 0 < w i) (hk : 0 < k)
    (Gd : ℕ → ι → ι → ℝ)
    (shrink : ∀ d i j, Gd d i j ≤ G i j * (1/2)^d) :
    ∃ d, ∀ i, act H (act (Gd d) w) i ≤ k * w i := by
  let b := weightedMax w (act H (act G w))
  let a := max b 1
  have ha : 0 < a := lt_of_lt_of_le zero_lt_one (le_max_right _ _)
  obtain ⟨d,hd⟩ := exists_pow_lt_of_lt_one (div_pos hk ha) (show (1:ℝ)/2 < 1 by norm_num)
  have hb : ∀ i, act H (act G w) i ≤ w i * a := (weightedMax_le hw).mp (le_max_left _ _)
  have hx (j : ι) : act (Gd d) w j ≤ act G w j * (1/2)^d := by
    unfold act
    rw [Finset.sum_mul]
    exact Finset.sum_le_sum fun t _ ↦ by
      rw [mul_right_comm (G j t)]
      exact mul_le_mul_of_nonneg_right (shrink d j t) (hw t).le
  refine ⟨d, fun i ↦ (act_scale hH hx i).trans ?_⟩
  apply (mul_le_mul_of_nonneg_right (hb i) (by positivity : 0 ≤ (1/2:ℝ)^d)).trans
  rw [mul_comm, ← mul_assoc, mul_comm _ (w i), mul_right_comm (w i)]
  nlinarith only [mul_le_mul_of_nonneg_right ((lt_div_iff₀ ha).mp hd).le (hw i).le]

end Charts
