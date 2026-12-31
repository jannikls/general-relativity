import RealTable
open Set Filter Topology FiniteSpin
namespace RealSum

theorem seam :
    Icc start (2675/6037) ∪ Ico (2675/6037) 1 = Ico start 1 ∧
    Icc start (2675/6037) ∩ Ico (2675/6037) 1 = {2675/6037} :=
  Bridge.seam (by norm_num [start]) (by norm_num)

variable {O G P W : Field}

theorem bridge (r : Inputs G P W rows)
    {x θ : ℝ} (hx : x ∈ Icc start (2675/6037)) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    (U:ℝ)/1000000 ≤ G x θ + P x θ + W x θ ∧
    (V:ℝ)/1000000 ≤ G x θ + P x θ + 3*W x θ := by
  rw [← leftEnd, ← Bridge.westEnd] at hx
  exact closed checked (by decide) r x hx θ ht

theorem join (r : Inputs G P W rows) (old : Bridge.FromSpin G P W (2675/6037)) :
    Bridge.FromSpin G P W start := by
  intro x hx θ ht
  rw [← seam.1] at hx
  rcases hx with h|h
  · obtain ⟨u,v⟩ := bridge r h ht
    exact ⟨le_trans (by norm_num [U]) u, le_trans (by norm_num [V]) v⟩
  · exact old x h θ ht

theorem allLatitudes (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (e : FiniteSpin.Inputs G Bridge.east) (w : FiniteSpin.Inputs G Bridge.west)
    (m : Bridge.Matter P W) (r : Inputs G P W rows)
    (sg : Symmetric G) (sp : Symmetric P) (sw : Symmetric W) :
    (∀ x ∈ Ico start 1, ∀ θ ∈ Icc 0 Real.pi,
      0.010339 ≤ G x θ + P x θ + W x θ ∧ 0.009387 ≤ G x θ + P x θ + 3*W x θ) ∧
    (∀ B : ℝ, ∀ᶠ x in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 Real.pi,
      B < G x θ + P x θ + W x θ ∧ B < G x θ + P x θ + 3*W x θ) := by
  obtain ⟨a,b⟩ := Bridge.combined old cap e w m
  refine ⟨reflect sg sp sw (join r a), ?_⟩
  intro B
  filter_upwards [b B] with x hx
  intro θ ht
  rcases le_total θ (Real.pi/2) with t|t
  · exact hx θ ⟨ht.1,t⟩
  · have h := hx (Real.pi-θ) ⟨sub_nonneg.mpr ht.2,by linarith⟩
    rwa [sg x θ,sp x θ,sw x θ] at h

end RealSum
#print axioms RealSum.seam
#print axioms RealSum.bridge
#print axioms RealSum.join
#print axioms RealSum.allLatitudes
