module
public import Contours.Caps
public import Reduction.Schur
public import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-! Blockwise radial accounting, and the 16 vertex tests used after
the direct interval Schur test is inconclusive. -/
@[expose] public section
namespace Contours

open Reduction Matrix Set
open scoped ComplexOrder

theorem radial_four {x y e : ℝ} (hx : 0 ≤ x) (h : x ≤ y+e) (hy : 0 ≤ y) (he : 0 ≤ e) :
    4/5 * x^2 - 4*e^2 ≤ y^2 := by
  nlinarith only [mul_nonneg (sub_nonneg.mpr h) (add_nonneg (add_nonneg hy he) hx),
    sq_nonneg (y-4*e)]

theorem slot_four {k : ℕ} {x N d bonus loss : ℝ} (y e : Fin k → ℝ)
    (hx : 0 ≤ x) (hN : 0 ≤ N) (hd : 0 ≤ d)
    (he : ∀ i, 0 ≤ e i) (hy : ∀ i, 0 ≤ y i) (h : ∀ i, x ≤ y i + e i*N)
    (hb : bonus ≤ 4*((k:ℝ)*d)/5) (hl : 4*d*(∑ i, e i^2) ≤ loss) :
    bonus*x^2 - loss*N^2 ≤ d * ∑ i, y i^2 := by
  have hc := Finset.sum_le_sum (s := Finset.univ)
    (fun i _ ↦ radial_four hx (h i) (hy i) (mul_nonneg (he i) hN))
  simp only [mul_pow, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul,
    Finset.card_univ, Fintype.card_fin, ← Finset.mul_sum, ← Finset.sum_mul] at hc
  linarith only [mul_le_mul_of_nonneg_right hb (sq_nonneg x),
    mul_le_mul_of_nonneg_right hl (sq_nonneg N), mul_le_mul_of_nonneg_left hc hd]

/-- Apply the mean value theorem separately to each real component
on the straight path in the box. Different entries can use different
witnesses. The fourth or any other displacement may be zero. -/
theorem secant_choice (f : ℝ → ℝ) (d : Fin 4 → ℝ → ℝ)
    (x lo hi : Fin 4 → ℝ) (hc : ContinuousOn f (Icc 0 1))
    (hd : ∀ t ∈ Ioo (0:ℝ) 1, HasDerivAt f (∑ i, x i * d i t) t)
    (hb : ∀ t ∈ Ioo (0:ℝ) 1, ∀ i, d i t ∈ Icc (lo i) (hi i)) :
    ∃ D : Fin 4 → ℝ, (∀ i, D i ∈ Icc (lo i) (hi i)) ∧
        f 1 = f 0 + ∑ i, x i * D i := by
  obtain ⟨t, ht, eq⟩ := exists_hasDerivAt_eq_slope f (fun t ↦ ∑ i, x i * d i t)
    (by norm_num : (0:ℝ) < 1) hc hd
  refine ⟨fun i ↦ d i t, hb t ht, ?_⟩
  rw [sub_zero, div_one] at eq
  exact eq.symm ▸ (by ring)

def corner (lo hi : Fin 4 → ℝ) (b : Fin 4 → Bool) (i : Fin 4) :=
  if b i then hi i else lo i

theorem corner_count : Fintype.card (Fin 4 → Bool) = 16 := by simp

/-- After fixing the state, each coefficient of the scalar affine
function has a definite sign. Select the minimizing endpoint. -/
theorem corner_positive {x lo hi : Fin 4 → ℝ} (hx : ∀ i, x i ∈ Icc (lo i) (hi i))
    (A : ℝ) (D : Fin 4 → ℝ)
    (hv : ∀ b, 0 < A + ∑ i, corner lo hi b i * D i) :
    0 < A + ∑ i, x i * D i := by
  classical
  refine (hv (fun i ↦ decide (D i < 0))).trans_le (add_le_add_right ?_ _)
  apply Finset.sum_le_sum
  intro i _
  by_cases hn : D i < 0
  · simpa [corner, hn] using mul_le_mul_of_nonpos_right (hx i).2 hn.le
  · simpa [corner, hn] using mul_le_mul_of_nonneg_right (hx i).1 (le_of_not_gt hn)

noncomputable def model (A : Form) (D : Fin 4 → Form) (x : Fin 4 → ℝ) : Form :=
  A + ∑ i, x i • D i

theorem model_qform (A : Form) (D : Fin 4 → Form) (x : Fin 4 → ℝ) (u : State) :
    qform (model A D x) u = qform A u + ∑ i, x i * qform (D i) u := by
  simp only [qform, model, add_mulVec, sum_mulVec, smul_mulVec, dotProduct_add,
    dotProduct_sum, dotProduct_smul, Complex.add_re, Complex.re_sum, Complex.smul_re, smul_eq_mul]

theorem model_positive {A : Form} {D : Fin 4 → Form} {x lo hi : Fin 4 → ℝ}
    (hx : ∀ i, x i ∈ Icc (lo i) (hi i)) (hh : (model A D x).IsHermitian)
    (hv : ∀ b, (model A D (corner lo hi b)).PosDef) :
    (model A D x).PosDef := by
  apply PosDef.of_dotProduct_mulVec_pos hh
  intro u hu
  rw [Complex.pos_iff]
  constructor
  · change 0 < qform _ _
    rw [model_qform]
    refine corner_positive hx _ (fun i ↦ qform (D i) u) (fun b ↦ ?_)
    rw [← model_qform]
    exact (qform_sign (hv b) u).2 hu
  · have him := congrArg Complex.im (hh.star_dotProduct_mulVec_comm u u)
    simp only [Complex.star_def, Complex.conj_im] at him
    linarith

theorem model_minors {A : Form} {D : Fin 4 → Form} {x lo hi : Fin 4 → ℝ}
    (hx : ∀ i, x i ∈ Icc (lo i) (hi i)) (hh : (model A D x).IsHermitian)
    (e : ChainFour ≃ Four)
    (hv : ∀ b, SchurPivots ((model A D (corner lo hi b)).submatrix e e)) :
    LeadingMinors (model A D x) := by
  have hp := model_positive hx hh (fun b ↦ ((hv b).minors e).positive)
  have h3 : (model A D x).toBlocks₁₁.PosDef := hp.submatrix Sum.inl_injective
  have h2 : (model A D x).toBlocks₁₁.toBlocks₁₁.PosDef := h3.submatrix Sum.inl_injective
  have h1 : (model A D x).toBlocks₁₁.toBlocks₁₁.toBlocks₁₁.PosDef :=
    h2.submatrix Sum.inl_injective
  exact ⟨hh, h1.det_pos, h2.det_pos, h3.det_pos, hp.det_pos⟩

end Contours
