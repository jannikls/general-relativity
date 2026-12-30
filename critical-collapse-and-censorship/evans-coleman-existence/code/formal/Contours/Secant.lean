module
public import Contours.Refinements

/-! Entrywise verification of the centered enclosure. The derivative
hypothesis is only needed along a single line from a base value to the
true value. The matrix may already include a congruence by the fixed
true sonic scaling. -/
@[expose] public section
namespace Contours

open Reduction Matrix Set

abbrev SlopeBox := Fin 4 → Four → Four → Set ℂ

/-- A rectangular complex interval encloses independent choices of
real and imaginary derivatives. -/
structure EntryPath (A B : ℂ) (x : Fin 4 → ℝ) (box : Fin 4 → Set ℂ) where
  f : ℝ → ℂ
  d : Fin 4 → ℝ → ℂ
  base : f 0 = A
  target : f 1 = B
  cont : ContinuousOn f (Icc 0 1)
  dr : ∀ t ∈ Ioo (0:ℝ) 1, HasDerivAt (fun z ↦ (f z).re) (∑ i, x i * (d i t).re) t
  di : ∀ t ∈ Ioo (0:ℝ) 1, HasDerivAt (fun z ↦ (f z).im) (∑ i, x i * (d i t).im) t
  hull : ∀ u ∈ Ioo (0:ℝ) 1, ∀ v ∈ Ioo (0:ℝ) 1, ∀ i,
    (⟨(d i u).re, (d i v).im⟩ : ℂ) ∈ box i

theorem EntryPath.chord {A B : ℂ} {x : Fin 4 → ℝ} {box : Fin 4 → Set ℂ}
    (P : EntryPath A B x box) :
    ∃ D : Fin 4 → ℂ, (∀ i, D i ∈ box i) ∧ B = A + ∑ i, x i • D i := by
  obtain ⟨u, hu, hr⟩ := exists_hasDerivAt_eq_slope (fun t ↦ (P.f t).re)
    (fun t ↦ ∑ i, x i * (P.d i t).re) (by norm_num : (0:ℝ) < 1)
    (Complex.continuous_re.comp_continuousOn P.cont) P.dr
  obtain ⟨v, hv, hi⟩ := exists_hasDerivAt_eq_slope (fun t ↦ (P.f t).im)
    (fun t ↦ ∑ i, x i * (P.d i t).im) (by norm_num : (0:ℝ) < 1)
    (Complex.continuous_im.comp_continuousOn P.cont) P.di
  refine ⟨fun i ↦ ⟨(P.d i u).re, (P.d i v).im⟩, P.hull u hu v hv, ?_⟩
  simp only [sub_zero, div_one, P.base, P.target] at hr hi
  apply Complex.ext <;> simp only [Complex.add_re, Complex.add_im, Complex.re_sum, Complex.im_sum,
    Complex.smul_re, Complex.smul_im, smul_eq_mul] <;> linarith

noncomputable def symSlope (D : Form) := (1/2:ℝ) • (D + Dᴴ)

theorem model_sym {A B : Form} (ha : A.IsHermitian) (hb : B.IsHermitian)
    {D : Fin 4 → Form} {x : Fin 4 → ℝ} (h : model A D x = B) :
    model A (fun i ↦ symSlope (D i)) x = B := by
  have he : (∑ i, x i • (D i)ᴴ) = (∑ i, x i • D i) := by
    apply add_left_cancel (a := A)
    change _ = model A D x
    rw [h]
    simpa only [model, conjTranspose_add, ha.eq, conjTranspose_sum, conjTranspose_smul,
      star_trivial, hb.eq] using congrArg Matrix.conjTranspose h
  have hs : ∀ i, x i • symSlope (D i) = (1/2:ℝ) • (x i • D i + x i • (D i)ᴴ) :=
    fun i ↦ by rw [symSlope, smul_comm, smul_add (x i)]
  simp only [model, hs, ← Finset.smul_sum, Finset.sum_add_distrib, he]
  rw [← two_smul ℝ (∑ i, x i • D i), smul_smul, one_div, inv_mul_cancel₀ (by norm_num),
    one_smul]
  exact h

/-- Conjugate entries can be averaged inside any family of mutually
conjugate convex boxes. This produces the same Hermitian true matrix
with one fixed set of Hermitian slopes shared by all 16 corners. -/
theorem secant_model {A B : Form} (ha : A.IsHermitian) (hb : B.IsHermitian)
    {x : Fin 4 → ℝ} {box : SlopeBox}
    (hs : ∀ i j k, ∀ z ∈ box i j k, ∀ w ∈ box i k j, (1/2:ℝ) • (z + star w) ∈ box i j k)
    (p : ∀ j k, EntryPath (A j k) (B j k) x (fun i ↦ box i j k)) :
    ∃ D : Fin 4 → Form, (∀ i, (D i).IsHermitian) ∧ (∀ i j k, D i j k ∈ box i j k) ∧
      model A D x = B := by
  choose d hd he using fun j k ↦ (p j k).chord
  let D : Fin 4 → Form := fun i j k ↦ d j k i
  have hm : model A D x = B := by
    apply Matrix.ext
    intro j k
    simp only [model, Matrix.add_apply, Matrix.sum_apply, Matrix.smul_apply]
    exact (he j k).symm
  refine ⟨fun i ↦ symSlope (D i), fun i ↦ ?_, ?_, model_sym ha hb hm⟩
  · exact (isHermitian_add_transpose_self (D i)).smul (star_trivial _)
  · intro i j k
    exact hs i j k _ (hd j k i) _ (hd k j i)

theorem secant_minors {A B : Form} (ha : A.IsHermitian) (hb : B.IsHermitian)
    {x lo hi : Fin 4 → ℝ} {box : SlopeBox}
    (hx : ∀ i, x i ∈ Icc (lo i) (hi i))
    (hs : ∀ i j k, ∀ z ∈ box i j k, ∀ w ∈ box i k j, (1/2:ℝ) • (z + star w) ∈ box i j k)
    (p : ∀ j k, EntryPath (A j k) (B j k) x (fun i ↦ box i j k))
    (e : ChainFour ≃ Four)
    (hv : ∀ D : Fin 4 → Form, (∀ i, (D i).IsHermitian) → (∀ i j k, D i j k ∈ box i j k) →
      ∀ b, SchurPivots ((model A D (corner lo hi b)).submatrix e e)) : LeadingMinors B := by
  obtain ⟨D,h₁,h₂,he⟩ := secant_model ha hb hs p
  subst B
  exact model_minors hx hb e (hv D h₁ h₂)

end Contours
