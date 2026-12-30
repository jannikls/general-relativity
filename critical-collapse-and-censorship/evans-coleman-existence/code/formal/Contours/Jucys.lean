module
public import Contours.Projection

/-! Skew projection with a common tensor slot. The unweighted lower
bound on each subset of slot transpositions is an explicit hypothesis.
The weighted estimate only needs that hypothesis for the indices with
negative quadratic pairing. -/
@[expose] public section
namespace Contours

variable {ι α : Type*} [Fintype ι] [Fintype α]

theorem weighted_subset (w f : ι → ℝ) {M D : ℝ} (hm : 0 ≤ M)
    (hw : ∀ i, 0 ≤ w i ∧ w i ≤ M) (h : ∀ s : Finset ι, D ≤ ∑ i ∈ s, f i) :
    M*D ≤ ∑ i, w i*f i := by
  classical
  apply (mul_le_mul_of_nonneg_left (h (Finset.univ.filter (fun i ↦ f i < 0))) hm).trans
  rw [Finset.mul_sum, Finset.sum_filter]
  apply Finset.sum_le_sum
  intro i _
  split
  next hi => exact mul_le_mul_of_nonpos_right (hw i).2 hi.le
  next hi => exact mul_nonneg (hw i).1 (le_of_not_gt hi)

theorem weighted_sqrt (w d : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hd : ∀ i, 0 ≤ d i) :
    (∑ i, w i * Real.sqrt (d i))^2 ≤ (∑ i, w i) * ∑ i, w i * d i := by
  have he := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i ↦ Real.sqrt (w i))
    (fun i ↦ Real.sqrt (w i) * Real.sqrt (d i))
  have hm : ∀ i, Real.sqrt (w i) * (Real.sqrt (w i) * Real.sqrt (d i)) =
      w i * Real.sqrt (d i) := fun i ↦ by
    rw [← mul_assoc, ← sq, Real.sq_sqrt (hw i)]
  simpa only [hm,mul_pow,Real.sq_sqrt (hw _),Real.sq_sqrt (hd _)] using he

noncomputable def quad (x : α → ℝ) : ℝ := ∑ r, (x r)^2

theorem quad_nonneg (x : α → ℝ) : 0 ≤ quad x :=
  Finset.sum_nonneg fun _ _ ↦ sq_nonneg _

theorem quad_swap (τ : α → α) (hi : Function.Involutive τ) (x : α → ℝ) :
    quad (fun r ↦ x r - x (τ r)) = 2*quad x - 2*∑ r, x r * x (τ r) := by
  let e : α ≃ α := ⟨τ,τ,hi,hi⟩
  have he : (∑ r, x (τ r)^2) = ∑ r, x r^2 := Equiv.sum_comp e (fun r ↦ x r^2)
  unfold quad
  simp only [sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    mul_assoc, ← Finset.mul_sum, he]
  ring

def SwapLower (τ : ι → α → α) : Prop :=
  ∀ (x : α → ℝ) (s : Finset ι),
    -2*quad x ≤ ∑ i ∈ s, ∑ r, x r * x (τ i r)

theorem weighted_swap (τ : ι → α → α) (ht : ∀ i, Function.Involutive (τ i))
    (hj : SwapLower τ) (x : α → ℝ) (w : ι → ℝ)
    {M : ℝ} (hm : 0 ≤ M) (hw : ∀ i, 0 ≤ w i ∧ w i ≤ M) :
    (∑ i, w i * quad (fun r ↦ x r - x (τ i r))) ≤
      (2*(∑ i, w i) + 4*M) * quad x := by
  have h := weighted_subset w _ hm hw (hj x)
  simp only [quad_swap _ (ht _), mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul]
  have hp := Finset.mul_sum Finset.univ (fun i ↦ w i * ∑ r, x r * x (τ i r)) 2
  simp only [mul_left_comm (2:ℝ)] at hp
  linarith only [h,hp]

theorem projected_pairing (τ : ι → α → α) (ht : ∀ i, Function.Involutive (τ i))
    (x : α → ℝ) (R : ι → α → ℝ) (hr : ∀ i r, R i (τ i r) = -R i r)
    (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hn : ∀ i, quad (R i) ≤ (w i)^2) :
    2*(∑ r, x r * ∑ i, R i r) ≤ ∑ i, w i * Real.sqrt (quad (fun r ↦ x r - x (τ i r))) := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_le_sum
  intro i _
  let dx := fun r ↦ x r - x (τ i r)
  have he : quad dx ≤ (2*(Real.sqrt (quad dx)/2))^2 := by
    rw [mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0), Real.sq_sqrt (quad_nonneg _)]
  have hp := skew_cauchy (τ i) (ht i) x (R i) (hr i) (by positivity) (hw i) he (hn i)
  rw [← Finset.mul_sum]
  change 2 * _ ≤ w i * Real.sqrt (quad dx)
  linarith only [(le_abs_self _).trans hp]

theorem projection_scalar {S C M : ℝ} (hs : 0 ≤ S)
    (h : (2*S)^2 ≤ C*((2*C+4*M)*S)) :
    S ≤ (C/2+M)*C ∨ S = 0 := by
  rcases hs.eq_or_lt with he|hp
  · exact Or.inr he.symm
  left
  apply (mul_le_mul_iff_left₀ hp).mp
  linarith only [h]

theorem projected_total (τ : ι → α → α) (ht : ∀ i, Function.Involutive (τ i))
    (hj : SwapLower τ) (R : ι → α → ℝ) (hr : ∀ i r, R i (τ i r) = -R i r)
    (w : ι → ℝ) {M : ℝ} (hm : 0 ≤ M) (hw : ∀ i, 0 ≤ w i ∧ w i ≤ M)
    (hn : ∀ i, quad (R i) ≤ (w i)^2) :
    quad (fun r ↦ ∑ i, R i r) ≤ ((∑ i, w i)/2 + M) * (∑ i, w i) := by
  let x := fun r ↦ ∑ i, R i r
  have he := projected_pairing τ ht x R hr w (fun i ↦ (hw i).1) hn
  have hu : ∑ r, x r * ∑ i, R i r = quad x := by simp only [x,quad,sq]
  rw [hu] at he
  have hs := quad_nonneg x
  have hw' : 0 ≤ ∑ i, w i := Finset.sum_nonneg fun i _ ↦ (hw i).1
  have h := weighted_sqrt w (fun i ↦ quad (fun r ↦ x r - x (τ i r)))
    (fun i ↦ (hw i).1) (fun i ↦ quad_nonneg _)
  have he' := (pow_le_pow_left₀ (by positivity) he 2).trans
    (h.trans (mul_le_mul_of_nonneg_left (weighted_swap τ ht hj x w hm hw) hw'))
  exact (projection_scalar hs he').elim id fun ha ↦ by
    change quad x ≤ _
    rw [ha]
    positivity

theorem projection_round {S C M : ℝ} (hc : 0 ≤ C) (hm : 0 ≤ M)
    (h : S ≤ (C/2+M)*C) :
    Real.sqrt S ≤ 0.708*(C+M) := by
  apply Real.sqrt_le_iff.mpr
  refine ⟨by positivity, h.trans ?_⟩
  nlinarith [sq_nonneg (C+M)]

end Contours
