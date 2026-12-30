module
public import Reduction.Bulk

/-!
Bridge a sequence of strict scalar pivots in any simultaneous ordering
to the leading minors used by Branch. In the numerical calculation the
sonic coordinate is eliminated last.
-/
@[expose] public section
namespace Reduction

open Matrix
open scoped ComplexOrder

noncomputable def eliminate {m : Type} (M : Matrix (Unit ⊕ m) (Unit ⊕ m) ℂ) : Matrix m m ℂ :=
  M.toBlocks₂₂ - M.toBlocks₁₂ᴴ * M.toBlocks₁₁⁻¹ * M.toBlocks₁₂

theorem eliminate_entry {m : Type} (M : Matrix (Unit ⊕ m) (Unit ⊕ m) ℂ) (i j : m) :
    eliminate M i j = M (.inr i) (.inr j) -
    star (M (.inl ()) (.inr i)) * M (.inl ()) (.inr j) / M (.inl ()) (.inl ()) := by
  simp [eliminate, Matrix.mul_apply, Ring.inverse_eq_inv, toBlocks₁₁, toBlocks₁₂, toBlocks₂₂]
  ring

theorem schur_step {m : Type} [Fintype m] [DecidableEq m]
    {M : Matrix (Unit ⊕ m) (Unit ⊕ m) ℂ} (hh : M.IsHermitian) (hp : 0 < M.toBlocks₁₁.det)
    (hs : (eliminate M).PosDef) : M.PosDef := by
  have ha := scalar_pos hp
  let := ha.isUnit.invertible
  have eq : fromBlocks M.toBlocks₁₁ M.toBlocks₁₂ M.toBlocks₁₂ᴴ M.toBlocks₂₂ = M := by
    rw [← fromBlocks_toBlocks M] at hh
    rw [(isHermitian_fromBlocks_iff.mp hh).2.1, fromBlocks_toBlocks]
  have hm := (ha.fromBlocks₁₁ M.toBlocks₁₂ M.toBlocks₂₂).mpr hs.posSemidef
  rw [eq] at hm
  apply hm.posDef_iff_det_ne_zero.mpr
  rw [← eq, det_fromBlocks₁₁, invOf_eq_nonsing_inv]
  exact mul_ne_zero hp.ne' hs.det_pos.ne'

abbrev ChainFour := Unit ⊕ (Unit ⊕ (Unit ⊕ Unit))

structure SchurPivots (M : Matrix ChainFour ChainFour ℂ) : Prop where
  hermitian : M.IsHermitian
  first : 0 < M.toBlocks₁₁.det
  second : 0 < (eliminate M).toBlocks₁₁.det
  third : 0 < (eliminate (eliminate M)).toBlocks₁₁.det
  fourth : 0 < (eliminate (eliminate (eliminate M))).det

theorem eliminate_hermitian {m : Type} {M : Matrix (Unit ⊕ m) (Unit ⊕ m) ℂ}
    (hh : M.IsHermitian) : (eliminate M).IsHermitian := by
  have ha : M.toBlocks₁₁.IsHermitian := hh.submatrix Sum.inl
  have hd : M.toBlocks₂₂.IsHermitian := hh.submatrix Sum.inr
  exact hd.sub (isHermitian_conjTranspose_mul_mul _ ha.inv)

theorem SchurPivots.positive {M : Matrix ChainFour ChainFour ℂ} (h : SchurPivots M) :
    M.PosDef := by
  have h2 := eliminate_hermitian h.hermitian
  have h3 := eliminate_hermitian h2
  exact schur_step h.hermitian h.first (schur_step h2 h.second
    (schur_step h3 h.third (scalar_pos h.fourth)))

theorem SchurPivots.minors {M : Form} (e : ChainFour ≃ Four)
    (h : SchurPivots (M.submatrix e e)) : LeadingMinors M := by
  have hp : M.PosDef := by
    simpa [submatrix_submatrix] using h.positive.submatrix e.symm.injective
  have h3 : M.toBlocks₁₁.PosDef := hp.submatrix Sum.inl_injective
  have h2 : M.toBlocks₁₁.toBlocks₁₁.PosDef := h3.submatrix Sum.inl_injective
  have h1 : M.toBlocks₁₁.toBlocks₁₁.toBlocks₁₁.PosDef := h2.submatrix Sum.inl_injective
  exact ⟨hp.isHermitian, h1.det_pos, h2.det_pos, h3.det_pos, hp.det_pos⟩

/-- With the sonic index last, subtracting |b| times the unscaled
squared off-diagonal entry in its pivot is exactly the update on
the scaled form. No division by the factor is used, even at zero. -/
theorem sonic_update (b a p : ℝ) (u : ℂ) :
    |b| *a - ‖(Real.sqrt |b| : ℂ)*u‖^2/p = |b| *(a - ‖u‖^2/p) := by
  rw [norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs,
    Real.sq_sqrt (abs_nonneg _)]
  ring

end Reduction
