module
public import ModeBounds.Counting
public import ModeBounds.Multiplier
public import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
public import Mathlib.Tactic.FinCases

/-!
Physical interface and coverage. Statements are parametric over the
reduction from the perturbation equations and the certified inequalities.
-/
@[expose] public section
namespace ModeBounds

open Function Matrix Module

/-- Two centre amplitudes and five shared sonic amplitudes. Reordering
the two scalar tests to the top moves each across five rows. -/
structure Transfers where
  U : Matrix (Fin 5) (Fin 2) ℂ
  Sminus : Matrix (Fin 5) (Fin 5) ℂ
  Splus : Matrix (Fin 5) (Fin 5) ℂ
  sound : Fin 5 → ℂ
  light : Fin 5 → ℂ

noncomputable def Transfers.rows (A : Transfers) : Matrix (Fin 2) (Fin 5) ℂ :=
  Matrix.of ![A.sound, A.light ᵥ* A.Splus]

noncomputable def Transfers.test (A : Transfers) : Matrix (Fin 2 ⊕ Fin 5) (Fin 2 ⊕ Fin 5) ℂ :=
  Matrix.fromBlocks 0 A.rows A.U A.Sminus

def Transfers.Matches (A : Transfers) : Prop :=
  ∃ (u : Fin 2 → ℂ) (v : Fin 5 → ℂ), (u ≠ 0 ∨ v ≠ 0) ∧
    A.U *ᵥ u + A.Sminus *ᵥ v = 0 ∧ A.sound ⬝ᵥ v = 0 ∧
    A.light ⬝ᵥ (A.Splus *ᵥ v) = 0

theorem Transfers.singular (A : Transfers) (h : A.Matches) : A.test.det = 0 := by
  obtain ⟨u, v, hne, h1, h2, h3⟩ := h
  have hr : A.rows *ᵥ v = 0 := by
    funext i
    fin_cases i
    · exact h2
    · rw [dotProduct_mulVec] at h3
      exact h3
  apply Matrix.exists_mulVec_eq_zero_iff.mp
  refine ⟨Sum.elim u v, ?_, ?_⟩
  · intro he
    rcases hne with hu|hv
    · exact hu (funext fun i ↦ congrFun he (.inl i))
    · exact hv (funext fun i ↦ congrFun he (.inr i))
  · rw [test, fromBlocks_mulVec, zero_mulVec, zero_add]
    change Sum.elim (A.rows *ᵥ v) (A.U *ᵥ u + A.Sminus *ᵥ v) = _
    rw [hr, h1]
    funext i
    cases i <;> rfl

/-- All estimates are on an open radial interval with two regular traces.
The witness includes a nonvanishing lower jet, so a failed gauge match
cannot be discarded by selecting the zero representative. -/
def NonzeroJet (s : ℂ) : Prop :=
  ∃ j : Jet, j.σ = s.re ∧ FluxData j ∧ SphereData j ∧
    ∃ z ∈ Set.Ioo 0 j.Z, ∃ i ≤ j.k+1, j.N z i ≠ 0

theorem no_jet (s : ℂ) : ¬ NonzeroJet s := by
  rintro ⟨j, _, h, b, z, hz, i, hi, hn⟩
  exact hn (multiplier_core h b z hz i hi)

/-- The finite-dimensional system contains the matching equations and,
if needed, resonant compatibility equations at the light cone. -/
structure GaugeProblem (s : ℂ) (physical : Prop) where
  dim : ℕ
  equations : ℕ
  size : equations ≤ dim
  L : (Fin dim → ℂ) →ₗ[ℂ] (Fin equations → ℂ)
  rhs : Fin equations → ℂ
  vector : ∀ a, L a = 0 → a ≠ 0 → NonzeroJet s
  metric : ∀ a, L a = rhs → physical → NonzeroJet s

theorem GaugeProblem.bijective {s : ℂ} {physical : Prop} (G : GaugeProblem s physical) :
    Bijective G.L := by
  have hi : Injective G.L := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro a ha
    by_contra hn
    exact no_jet s (G.vector a ha hn)
  have he : finrank ℂ (Fin G.dim → ℂ) = finrank ℂ (Fin G.equations → ℂ) :=
    le_antisymm (LinearMap.finrank_le_finrank_of_injective hi) (by simpa using G.size)
  exact ⟨hi, (LinearMap.injective_iff_surjective_of_finrank_eq_finrank he).mp hi⟩

theorem GaugeProblem.excludes {s : ℂ} {physical : Prop} (G : GaugeProblem s physical) :
    ¬ physical := by
  obtain ⟨a, ha⟩ := G.bijective.2 G.rhs
  exact fun hp ↦ no_jet s (G.metric a ha hp)

/-- The finite alternatives distinguish genuine scalar zeros from each
of the two low-degree gauge mechanisms. -/
inductive FiniteLink (r : ℂ) (s : ℂ) (physical : Prop) : ℕ → Prop
  | monopole (B : Count) (hs : s ∈ B.region.K)
      (labels : ∀ z ∈ B.known, z = r ∨ z = 1/2)
      (necessary : physical → B.f s = 0 ∧ (s = 1/2 → Generalized B.f s)) :
      FiniteLink r s physical 0
  | dipole (B : Count) (hs : s ∈ B.region.K) (G : DipoleGauge B.f s)
      (label : s ∈ B.known → G.a s = 0)
      (necessary : physical → ∃ u v : ℂ,
        G.K s * u + B.f s * v = 0 ∧ G.a s * v - G.b s * u ≠ 0) :
      FiniteLink r s physical 1
  | radiative (l : ℕ) (B : Count) (hs : s ∈ B.region.K)
      (empty : B.known = ∅) (A : Transfers) (c : ℂ)
      (normalization : B.f s = c * A.test.det) (necessary : physical → A.Matches) :
      FiniteLink r s physical (l+2)
  | emptyBox (l : ℕ) (B : Count) (hs : s ∈ B.region.K)
      (empty : B.known = ∅) (necessary : physical → B.f s = 0) :
      FiniteLink r s physical l

theorem FiniteLink.classify {r s : ℂ} {physical : Prop} {l : ℕ}
    (h : FiniteLink r s physical l) (hp : physical) : l = 0 ∧ s = r := by
  cases h with
  | monopole B hs labels necessary =>
    obtain ⟨hz, hm⟩ := necessary hp
    obtain ⟨hk, hsimple⟩ := B.exhaust s hs hz
    exact ⟨rfl, (labels s hk).resolve_right (fun he ↦ no_generalized hz hsimple (hm he))⟩
  | dipole B hs G label necessary =>
    obtain ⟨u, v, hrow, hne⟩ := necessary hp
    have hz : B.f s = 0 → G.a s = 0 ∧ deriv B.f s ≠ 0 := by
      intro he
      obtain ⟨hk, hsimple⟩ := B.exhaust s hs he
      exact ⟨label hk, hsimple⟩
    exact False.elim (hne (G.no_physical (B.analytic s hs).differentiableAt hz hrow))
  | radiative l B hs empty A c norm necessary =>
    have hd := A.singular (necessary hp)
    rw [hd, mul_zero] at norm
    exact False.elim (B.no_zero empty s hs norm)
  | emptyBox l B hs empty necessary =>
    exact False.elim (B.no_zero empty s hs (necessary hp))

def HalfPlane (s : ℂ) : Prop := -(1:ℝ)/1000 ≤ s.re

/-- Pointwise version, which remains usable in a partial cover. -/
def Covered (P : ℕ → ℂ → Prop) (r : ℂ) (l : ℕ) (s : ℂ) : Prop :=
  Nonempty (GaugeProblem s (P l s)) ∨ FiniteLink r s (P l s) l

theorem Covered.classify {P : ℕ → ℂ → Prop} {r : ℂ} {l : ℕ} {s : ℂ}
    (h : Covered P r l s) (hp : P l s) : l = 0 ∧ s = r := by
  rcases h with h|h
  · obtain ⟨G⟩ := h
    exact False.elim (G.excludes hp)
  · exact h.classify hp

/-- The polar cover can use arbitrary degree and growth sectors.
Axial exclusion is a separate physical input. -/
theorem all_degrees {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (cover : ∀ l s, HalfPlane s → Covered P r l s)
    (axial : ∀ l s, HalfPlane s → ¬ A l s) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs
  refine ⟨⟨(cover l s hs).classify, ?_⟩, axial l s hs⟩
  rintro ⟨rfl, rfl⟩
  exact existsMode

theorem sufficient_cover {P : ℕ → ℂ → Prop} {r : ℂ} (L : ℕ) (F S : ℝ)
    (tail : ∀ l s, HalfPlane s → (L ≤ l ∨ F ≤ ‖s‖ ∨ S ≤ s.re) →
      Nonempty (GaugeProblem s (P l s)))
    (boxes : ∀ l s, HalfPlane s → l < L → |s.im| < F → s.re < S →
      FiniteLink r s (P l s) l) : ∀ l s, HalfPlane s → Covered P r l s := by
  intro l s hs
  by_cases h : L ≤ l ∨ F ≤ ‖s‖ ∨ S ≤ s.re
  · exact Or.inl (tail l s hs h)
  · push Not at h
    exact Or.inr (boxes l s hs h.1 ((Complex.abs_im_le_norm _).trans_lt h.2.1) h.2.2)

end ModeBounds
