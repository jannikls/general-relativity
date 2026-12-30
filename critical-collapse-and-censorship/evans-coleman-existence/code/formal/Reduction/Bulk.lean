module
public import ModeBounds.Matrix
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.LinearAlgebra.Matrix.SchurComplement
public import Mathlib.Analysis.RCLike.Basic

/-!
A strict Sylvester test for the four complex amplitudes. Reorder them
before supplying the witness, if desired. All arithmetic tests refer
to the scaled form. The transfer back uses a nonzero scale only away
from sound.
-/
@[expose] public section
namespace Reduction

open Matrix
open scoped ComplexOrder

theorem scalar_pos {M : Matrix Unit Unit ℂ} (h : 0 < M.det) : M.PosDef := by
  rw [det_unique] at h
  have he : M = diagonal (fun _ ↦ M default default) := by
    ext i j
    cases i
    cases j
    simp
  rw [he]
  exact PosDef.diagonal (fun _ ↦ h)

theorem sylvester_step {m : Type} [Fintype m] [DecidableEq m]
    {M : Matrix (m ⊕ Unit) (m ⊕ Unit) ℂ} (hh : M.IsHermitian)
    (hp : M.toBlocks₁₁.PosDef) (hd : 0 < M.toBlocks₁₁.det) (hf : 0 < M.det) :
    M.PosDef := by
  let := hp.isUnit.invertible
  have eq : fromBlocks M.toBlocks₁₁ M.toBlocks₁₂ M.toBlocks₁₂ᴴ M.toBlocks₂₂ = M := by
    rw [← fromBlocks_toBlocks M] at hh
    rw [(isHermitian_fromBlocks_iff.mp hh).2.1, fromBlocks_toBlocks]
  have hs : (M.toBlocks₂₂ - M.toBlocks₁₂ᴴ * M.toBlocks₁₁⁻¹ * M.toBlocks₁₂).PosDef := by
    apply scalar_pos
    rw [← eq, det_fromBlocks₁₁, invOf_eq_nonsing_inv] at hf
    exact pos_of_mul_pos_right hf hd.le
  have hm := (hp.fromBlocks₁₁ M.toBlocks₁₂ M.toBlocks₂₂).mpr hs.posSemidef
  rw [eq] at hm
  exact hm.posDef_iff_det_ne_zero.mpr hf.ne'

abbrev Four := ((Unit ⊕ Unit) ⊕ Unit) ⊕ Unit
abbrev Form := Matrix Four Four ℂ
abbrev State := Four → ℂ

structure LeadingMinors (M : Form) : Prop where
  hermitian : M.IsHermitian
  first : 0 < M.toBlocks₁₁.toBlocks₁₁.toBlocks₁₁.det
  second : 0 < M.toBlocks₁₁.toBlocks₁₁.det
  third : 0 < M.toBlocks₁₁.det
  fourth : 0 < M.det

theorem LeadingMinors.positive {M : Form} (h : LeadingMinors M) : M.PosDef := by
  have h₃ := h.hermitian.submatrix Sum.inl
  have h₂ := h₃.submatrix Sum.inl
  exact sylvester_step h.hermitian
    (sylvester_step h₃ (sylvester_step h₂ (scalar_pos h.first) h.first h.second)
      h.second h.third) h.third h.fourth

noncomputable def sonicScale (b : ℝ) (i : Four) : Form :=
  diagonal (fun j ↦ if j = i then ↑(Real.sqrt |b|) else 1)

theorem scale_unit {b : ℝ} (hb : b ≠ 0) (i : Four) : IsUnit (sonicScale b i) := by
  refine isUnit_diagonal.mpr (Pi.isUnit_iff.mpr fun j ↦ isUnit_iff_ne_zero.mpr ?_)
  dsimp
  split
  · exact Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.mpr (abs_pos.mpr hb)).ne'
  · exact one_ne_zero

theorem scaled_bhat {B : Form} {b : ℝ} {i : Four} (hb : b ≠ 0)
    (h : LeadingMinors ((sonicScale b i)ᴴ * B * sonicScale b i)) : B.PosDef :=
  (scale_unit hb i).posDef_star_left_conjugate_iff.mp h.positive

noncomputable def qform (B : Form) (u : State) : ℝ :=
  (star u ⬝ᵥ (B *ᵥ u)).re

theorem qform_sign {B : Form} (h : B.PosDef) (u : State) :
    0 ≤ qform B u ∧ (u ≠ 0 → 0 < qform B u) :=
  ⟨(Complex.nonneg_iff.mp (h.posSemidef.dotProduct_mulVec_nonneg u)).1,
    fun hu ↦ (Complex.pos_iff.mp (h.dotProduct_mulVec_pos hu)).1⟩

end Reduction
