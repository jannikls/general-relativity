module
public import KerrAdS.Projection
public import Mathlib.MeasureTheory.Function.L2Space
public import Mathlib.MeasureTheory.Function.LpSpace.ContinuousFunctions

/-! A bounded continuous spin representative on an angular chart of
full measure vanishes pointwise once its Hilbert vector is zero. -/
@[expose] public section
noncomputable section
namespace KerrAdS
open Set MeasureTheory

variable {Ω : Type*} [TopologicalSpace Ω] [MeasurableSpace Ω] [BorelSpace Ω]
    (μ : Measure Ω) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]

def sliceL2 (v : ℝ → BoundedContinuousFunction Ω ℂ) (x : ℝ) : Lp ℂ 2 μ :=
  BoundedContinuousFunction.toLp 2 μ ℂ (v x)

/-- Every exterior time and radius and every angle on the chosen chart.
The projected equations and horizon profiles are supplied for every label. -/
theorem pointwiseA {a q R : ℝ} (h : HR a q) (hR : 0 < R) (hq : R^2 = q)
    (e : Spectrum a q (Lp ℂ 2 μ)) (vPlus vMinus : ℝ → ℝ → BoundedContinuousFunction Ω ℂ)
    (modes : ∀ t i, Projected R e (sliceL2 μ (vPlus t)) (sliceL2 μ (vMinus t)) i) :
    ∀ t x, x ∈ Ioo (0:ℝ) 1 → ∀ u, vPlus t x u = 0 ∧ vMinus t x u = 0 := by
  intro t x hx u
  obtain ⟨hp,hn⟩ := projectedA h hR hq e _ _ (modes t) x hx
  have point {v : ℝ → BoundedContinuousFunction Ω ℂ} (hv : sliceL2 μ v x = 0) : v x u = 0 := by
    have he : v x = 0 := by
      apply BoundedContinuousFunction.toLp_injective (p := 2) (𝕜 := ℂ) μ
      rw [map_zero]
      exact hv
    rw [he]
    rfl
  exact ⟨point hp,point hn⟩

end KerrAdS
