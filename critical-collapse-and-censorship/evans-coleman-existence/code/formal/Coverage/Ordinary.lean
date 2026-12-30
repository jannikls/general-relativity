module
public import Charts.Envelope
public import Mathlib.Analysis.Calculus.Deriv.Prod
public import Mathlib.Analysis.ODE.Gronwall

/-! Ordinary chart estimates. Each chart uses a parameter from zero to one,
so its derivative bound already includes the length of the step.
The entries may take values in any real normed space. -/
@[expose] public section
namespace Coverage
open Charts Set

variable {ι : Type*} [Fintype ι] [Nonempty ι]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- A positive weight may be chosen separately on each chart and
each enclosing disk. Only its check against G is needed. -/
theorem weighted_growth {f d : ℝ → ι → E} {G : ι → ι → ℝ} {w : ι → ℝ}
    {L U b : ℝ} (hL : 0 < L) (hl : ∀ i, L ≤ w i) (hu : ∀ i, w i ≤ U)
    (hg : ∀ i j, 0 ≤ G i j) (hw : ∀ i, act G w i ≤ b * w i)
    (hf : ∀ i, ContinuousOn (fun x ↦ f x i) (Icc 0 1))
    (hd : ∀ x ∈ Ico (0:ℝ) 1, ∀ i, HasDerivAt (fun t ↦ f t i) (d x i) x)
    (ha : ∀ i, ‖f 0 i‖ ≤ 1) (hm : ∀ x ∈ Ico (0:ℝ) 1, ∀ i,
      ‖d x i‖ ≤ act G (fun j ↦ ‖f x j‖) i) :
    ∀ i, ‖f 1 i‖ ≤ U / L * Real.exp b := by
  let T : (ι → E) → (ι → E) := fun y i ↦ (w i)⁻¹ • y i
  have hp (i : ι) : 0 < w i := hL.trans_le (hl i)
  have ht (y : ι → E) (i : ι) : ‖T y i‖ = ‖y i‖ / w i := by
    simp only [T,norm_smul,norm_inv,Real.norm_of_nonneg (hp i).le,div_eq_inv_mul]
  have lift (y : ι → E) (i : ι) : ‖y i‖ ≤ w i * ‖T y‖ := by
    have h := norm_le_pi_norm (T y) i
    rwa [ht,div_le_iff₀ (hp i),mul_comm] at h
  have init : ‖T (f 0)‖ ≤ 1 / L := by
    apply (pi_norm_le_iff_of_nonempty _).mpr
    intro i
    rw [ht]
    exact div_le_div₀ (by norm_num) (ha i) hL (hl i)
  have cont : ContinuousOn (fun x ↦ T (f x)) (Icc 0 1) := by
    exact continuousOn_pi.mpr fun i ↦ (hf i).const_smul _
  have deriv : ∀ x ∈ Ico (0:ℝ) 1, HasDerivWithinAt (fun t ↦ T (f t)) (T (d x)) (Ici x) x := by
    intro x hx
    apply HasDerivAt.hasDerivWithinAt
    exact hasDerivAt_pi.mpr fun i ↦ (hd x hx i).const_smul _
  have bound : ∀ x ∈ Ico (0:ℝ) 1, ‖T (d x)‖ ≤ b * ‖T (f x)‖ + 0 := by
    intro x hx
    apply (pi_norm_le_iff_of_nonempty _).mpr
    intro i
    rw [ht,div_le_iff₀ (hp i),add_zero]
    refine (hm x hx i).trans ((act_scale hg (lift (f x)) i).trans ?_)
    rw [mul_right_comm b]
    exact mul_le_mul_of_nonneg_right (hw i) (norm_nonneg _)
  have h := norm_le_gronwallBound_of_norm_deriv_right_le cont deriv init bound 1
    (right_mem_Icc.mpr zero_le_one)
  rw [gronwallBound_ε0,sub_zero,mul_one] at h
  intro i
  apply (lift (f 1) i).trans
  rw [div_eq_mul_one_div U, mul_assoc]
  exact mul_le_mul (hu i) h (norm_nonneg _) ((hp i).le.trans (hu i))

/- The extra diagonal trace charge in the transposed system. -/
omit [Nonempty ι] in
theorem adjoint_majorant [DecidableEq ι] {A : Matrix ι ι ℂ} {G : Matrix ι ι ℝ}
    (h : Bounds A G) :
    Bounds ((Matrix.trace A) • (1 : Matrix ι ι ℂ) - A.transpose)
      ((Matrix.trace G) • (1 : Matrix ι ι ℝ) + G.transpose) := by
  have tr : ‖Matrix.trace A‖ ≤ Matrix.trace G :=
    (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ ↦ h i i)
  rw [sub_eq_add_neg]
  refine (Bounds.one.scale tr).add ?_
  intro i j
  simpa only [Matrix.neg_apply,norm_neg,Matrix.transpose_apply] using h j i

/-- Two blocks of a balanced transfer tree are multiplied with
the later block on the left. -/
theorem block_order {R : Type*} [Monoid R] (earlier later : List R) :
    (earlier ++ later).reverse.prod = later.reverse.prod * earlier.reverse.prod := by
  rw [List.reverse_append, List.prod_append]

end Coverage
