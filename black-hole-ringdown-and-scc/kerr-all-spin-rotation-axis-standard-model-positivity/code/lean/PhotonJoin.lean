import PhotonTable
open Set Filter Topology FiniteSpin
namespace Photon
variable {O G P W : Field}

theorem seam :
    Icc start RealSum.start ∪ Ico RealSum.start 1 = Ico start 1 ∧
    Icc start RealSum.start ∩ Ico RealSum.start 1 = {RealSum.start} :=
  Bridge.seam (by norm_num [start,RealSum.start]) (by norm_num [RealSum.start])

theorem north (r : Inputs G P W rows)
    {x θ : ℝ} (hx : x ∈ Icc start RealSum.start) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    (U:ℝ)/1000000 + bonus ≤ G x θ + P x θ + W x θ ∧
    (V:ℝ)/1000000 + bonus ≤ G x θ + P x θ + 3*W x θ := by
  rw [← leftEnd, ← RealSum.leftEnd] at hx
  exact closed checked (by decide) r x hx θ ht

theorem bridge (r : Inputs G P W rows)
    (sg : RealSum.Symmetric G) (sp : RealSum.Symmetric P) (sw : RealSum.Symmetric W)
    {x θ : ℝ} (hx : x ∈ Icc start RealSum.start) (ht : θ ∈ Icc 0 Real.pi) :
    (U:ℝ)/1000000 + bonus ≤ G x θ + P x θ + W x θ ∧
    (V:ℝ)/1000000 + bonus ≤ G x θ + P x θ + 3*W x θ := by
  rcases le_total θ (Real.pi/2) with t|t
  · exact north r hx ⟨ht.1,t⟩
  · have h := north r hx (θ := Real.pi-θ) ⟨sub_nonneg.mpr ht.2,by linarith⟩
    rwa [sg x θ,sp x θ,sw x θ] at h

theorem allLatitudes (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (e : FiniteSpin.Inputs G Bridge.east) (w : FiniteSpin.Inputs G Bridge.west)
    (m : Bridge.Matter P W) (r : RealSum.Inputs G P W RealSum.rows)
    (i : Inputs G P W rows)
    (sg : RealSum.Symmetric G) (sp : RealSum.Symmetric P) (sw : RealSum.Symmetric W) :
    (∀ x ∈ Ico start 1, ∀ θ ∈ Icc 0 Real.pi,
      0.010339 ≤ G x θ + P x θ + W x θ ∧ 0.009387 ≤ G x θ + P x θ + 3*W x θ) ∧
    (∀ B : ℝ, ∀ᶠ x in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 Real.pi,
      B < G x θ + P x θ + W x θ ∧ B < G x θ + P x θ + 3*W x θ) := by
  obtain ⟨h,limit⟩ := RealSum.allLatitudes old cap e w m r sg sp sw
  refine ⟨?_,limit⟩
  intro x hx θ ht
  rw [← seam.1] at hx
  rcases hx with a|a
  · obtain ⟨u,v⟩ := bridge i sg sp sw a ht
    exact ⟨le_trans (by norm_num [U,bonus]) u, le_trans (by norm_num [V,bonus]) v⟩
  · exact h x a θ ht

theorem third : (1:ℝ)/3 ∈ Icc start RealSum.start := by
  constructor <;> norm_num [start,RealSum.start]
theorem leftClosed : start ∈ Ico start 1 :=
  ⟨le_rfl,by norm_num [start]⟩
theorem rightOpen : (1:ℝ) ∉ Ico start 1 := by simp

end Photon
#print axioms Photon.seam
#print axioms Photon.north
#print axioms Photon.bridge
#print axioms Photon.allLatitudes
#print axioms Photon.third
#print axioms Photon.leftClosed
#print axioms Photon.rightOpen
