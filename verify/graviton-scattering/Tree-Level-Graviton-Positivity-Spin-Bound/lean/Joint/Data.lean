import Joint.Core
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

noncomputable section
namespace QG
open MeasureTheory Set
set_option linter.concreteInstances false

def weight (B : Bool) (j : ℕ) : ℝ := (2*j+1) * (if B then 1 else 2)

def band (B : Bool) (j : ℕ) (f : ℝ → ℝ) (a : Atom) : ℝ :=
  if a.B = B ∧ a.J = j then f a.x else 0

/-- Domination of each *actual* wave of W μ by the capped reference.
The factor x^3 is part of the density, not of the observable. -/
structure CapData [MeasurableSpace Atom] (μ : Measure Atom) (W : ℝ) : Prop where
  positive : 0 < W
  see : ∀ B j, MeasurableSet {a : Atom | a.B = B ∧ a.J = j}
  dominated : ∀ B j (f : ℝ → ℝ), Measurable f → (∀ x ∈ Ioc (0:ℝ) 1, 0 ≤ f x) →
    IntegrableOn (fun x => x^3 * f x) (Ioc 0 1) →
    Integrable (band B j f) μ ∧ W * (∫ a, band B j f a ∂μ) ≤
      weight B j * ∫ x in Ioc (0:ℝ) 1, x^3 * f x

def branch (B : Bool) (i : ℕ) (a : Atom) : ℝ :=
  if a.B = B then (a.x⁻¹)^i else 0

/-- S = p+m, N = 1/u. The six old trace fields are integrals of μ:
A_i = 4 S E[1_A x^(i−2)] and similarly for B. -/
structure TraceData [MeasurableSpace Atom] (μ : Measure Atom) (S N : ℝ) : Prop where
  quartic : 0 < S
  invA : Integrable (branch false 2) μ
  invB : Integrable (branch true 2) μ
  invA₁ : Integrable (branch false 1) μ
  invB₁ : Integrable (branch true 1) μ
  trace : 4*S*((∫ a, branch false 2 a ∂μ) + ∫ a, branch true 2 a ∂μ) = N
  balance : (∫ a, branch false 1 a ∂μ) = ∫ a, branch true 1 a ∂μ

structure Joint [MeasurableSpace Atom] (μ : Measure Atom) (q h w : ℝ) (N : ℕ) : Prop where
  support : ∀ᵐ a ∂μ, Admiss a
  one : Mean μ mass 1
  cubic : Mean μ exchange q
  positive : 0 < q
  rows : ∀ i j, i < j → 2 ≤ i+j → i+j ≤ N → Mean μ (row (diff i j)) 0
  sign : ∃ σ, Mean μ σ h ∧ ∀ᵐ a ∂μ, |σ a| ≤ 1 - inB a
  sector : ∃ p, Mean μ inB p
  wave : Mean μ inB4 w
  joint : ∃ W S Nscreen, CapData μ W ∧ TraceData μ S Nscreen

variable [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}

theorem Joint.noEdge (H : Joint μ q h w N) :
    ∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1 := by
  obtain ⟨W, _, _, C, _⟩ := H.joint
  let f := ({1} : Set ℝ).indicator (fun _ => (1:ℝ))
  have hm : Measurable f := measurable_const.indicator (measurableSet_singleton 1)
  have hn : ∀ x ∈ Ioc (0:ℝ) 1, 0 ≤ f x := by
    intro x _
    simp only [f, Set.indicator, Set.mem_singleton_iff]
    split <;> norm_num
  have he : (fun x => x^3 * f x) =ᵐ[volume.restrict (Ioc (0:ℝ) 1)] (fun _ => 0) := by
    apply ae_restrict_of_ae
    have hu : ∀ᵐ x : ℝ ∂volume, x ≠ 1 := by rw [ae_iff]; simp
    filter_upwards [hu] with x hx
    simp [f, hx]
  obtain ⟨hi,hb⟩ := C.dominated true 4 f hm hn ((integrable_zero _ _ _).congr he.symm)
  rw [integral_congr_ae he, integral_zero, mul_zero] at hb
  have hz : (∫ a, band true 4 f a ∂μ) ≤ 0 := nonpos_of_mul_nonpos_right hb C.positive
  have hp : ∀ᵐ a ∂μ, 0 ≤ band true 4 f a := by
    filter_upwards [H.support] with a ha
    unfold band
    split
    · exact hn _ ha.2
    · exact le_rfl
  have hv := (integral_eq_iff_of_ae_le (integrable_zero Atom ℝ μ) hi hp).mp
    (by simpa using le_antisymm (integral_nonneg_of_ae hp) hz)
  filter_upwards [H.support,hv] with a ha hc hb' hj
  apply lt_of_le_of_ne ha.2.2
  intro hx
  simp [band,hb',hj,f,hx] at hc

end QG
