import Ledger
open Set FiniteSpin Filter Topology
namespace Repair
variable {O G P W : Field}

theorem seam : Icc start Photon.start ∪ Ico Photon.start 1 = Ico start 1 ∧
    Icc start Photon.start ∩ Ico Photon.start 1 = {Photon.start} :=
  Bridge.seam (by norm_num [start,Photon.start]) (by norm_num [Photon.start])

theorem bridge (i : Inputs G P W rows)
    (sg : RealSum.Symmetric G) (sp : RealSum.Symmetric P) (sw : RealSum.Symmetric W)
    {x θ : ℝ} (hx : x ∈ Icc start Photon.start) (ht : θ ∈ Icc 0 Real.pi) :
    (U:ℝ)/1000000 ≤ G x θ + P x θ + W x θ ∧ (V:ℝ)/1000000 ≤ G x θ + P x θ + 3*W x θ := by
  rw [← startEq,← seamEq] at hx
  exact reflect tiled nonempty validated i sg sp sw hx ht

theorem allLatitudes (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (e : FiniteSpin.Inputs G Bridge.east) (w : FiniteSpin.Inputs G Bridge.west)
    (m : Bridge.Matter P W) (r : RealSum.Inputs G P W RealSum.rows)
    (prev : Photon.LossInputs G P W) (i : Inputs G P W rows)
    (sg : RealSum.Symmetric G) (sp : RealSum.Symmetric P) (sw : RealSum.Symmetric W) :
    (∀ x ∈ Ico start 1, ∀ θ ∈ Icc 0 Real.pi,
      0.010339 ≤ G x θ + P x θ + W x θ ∧ 0.009387 ≤ G x θ + P x θ + 3*W x θ) ∧
    (∀ B : ℝ, ∀ᶠ x in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 Real.pi,
      B < G x θ + P x θ + W x θ ∧ B < G x θ + P x θ + 3*W x θ) := by
  refine ⟨?_,(RealSum.allLatitudes old cap e w m r sg sp sw).2⟩
  intro x hx θ ht
  rw [← seam.1] at hx
  rcases hx with a|a
  · obtain ⟨u,v⟩ := bridge i sg sp sw a ht
    exact ⟨le_trans (by norm_num [U]) u,le_trans (by norm_num [V]) v⟩
  · exact Photon.lossUnion old cap e w m r prev sg sp sw x a θ ht

theorem atStart : start ∈ Ico start 1 := ⟨le_rfl,by norm_num [start]⟩
theorem extremalExcluded : (1:ℝ) ∉ Ico start 1 := by simp
theorem positive : 0 < start := by norm_num [start]
theorem belowThreeTenths : start < 3/10 := by norm_num [start]
theorem reaches : (165:ℝ)/557 ∈ Icc start Photon.start := by
  constructor <;> norm_num [start,Photon.start]
theorem lengthCovered : 1-start = 392/557 := by norm_num [start]
end Repair
#print axioms Repair.seam
#print axioms Repair.bridge
#print axioms Repair.allLatitudes
